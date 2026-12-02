/*
 * likelihood_benchmark.cpp
 *
 * Full-tree-traversal log-likelihood benchmark, BEAGLE (CPU) vs libpll-2,
 * after the "PLL versus BEAGLE" experiment of Flouri et al. (2015), Syst.
 * Biol. 64(2):356: a random rooted binary tree with N taxa, random data, every
 * traversal recomputes all N-1 post-order partials, and the metric is partials
 * entries updated per second from the fastest traversal (entries counted with
 * the unpadded number of states).
 *
 * Models (--model), one rate category of rate 1 (no Gamma) in both:
 *   jc69  JC69 nucleotide model (4 states), precomputed by jc69_model.R into
 *         jc69_model.h.
 *   gy94  GY94 codon model (61 states) with uniform codon frequencies (1/61),
 *         the universal code without the stop codons TAA, TAG, TGA,
 *         transition/transversion ratio kappa and dN/dS omega. Codon states
 *         0..60 are the sense codons in ACGT order. The exchangeability of
 *         codons i != j is 0 if they differ at more than one position, else
 *         kappa (transition) or 1 (transversion), times omega if
 *         nonsynonymous; Q is normalized to one substitution per unit time.
 *         Precomputed by gy94_model.R into gy94_model.h (kappa = 2,
 *         omega = 0.2; rerun the script to change them). Both libraries pad
 *         61 states to 62.
 * libpll gets each model's exchangeabilities and decomposes Q itself (once,
 * cached); BEAGLE gets the eigensystem (uniform frequencies make Q symmetric,
 * so V^-1 = V^T).
 *
 * One library per process (--lib); both run double-precision SSE kernels on
 * one thread (BEAGLE: CPU-4State-SSE-Double or the general-state
 * CPU-SSE-Double; libpll: SSE kernels). BEAGLE gets compact
 * tip states. libpll tips:
 *   jc69  PLL_ATTRIB_PATTERN_TIP (tip-tip lookup tables).
 *   gy94  no PATTERN_TIP, so tips are full one-hot partials (CLVs in libpll's
 *         terms): with PATTERN_TIP libpll would rebuild a lookup of all 61x61
 *         tip-state pairs (2^12 * 62 doubles) for every tip-tip operation, a
 *         fixed cost per traversal that dominates small alignments and makes
 *         libpll slower at every site count.
 * Two scaling conditions (--scaling):
 *   none    no scale buffers in either library. Large trees underflow into
 *           denormals (above ~500 taxa for jc69), which slows x86 kernels.
 *   scaled  BEAGLE: BEAST's default dynamic scaling. Scale factors are
 *           computed once during setup, and every traversal then re-applies
 *           them (SCALING_MANUAL | SCALERS_RAW).
 *           libpll: its per-site threshold scalers at every internal node.
 *
 * Inputs never change between reps, so the 2N-2 transition matrices are built
 * once in setup, each library with its own code. Timed stages of each
 * traversal: partials (one update-partials call, including any scaling inside
 * it) and root (root log-likelihood); core = partials + root. Each run times
 * exactly --reps traversals (default 100) with no warm-up; the lnL is computed
 * in every traversal but discarded (libpll-2's 61-state SSE root lnL is known
 * to be wrong).
 *
 * The CSV columns depend on the model: gy94 rows also have kappa and omega
 * (after cats), which is how plot_benchmark.R recognizes codon sweeps.
 *
 * Node numbering: tips 0..N-1, internal nodes N..2N-2, root 2N-2. Operation k
 * writes node N+k; an edge's transition matrix is indexed by its child node.
 */

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <vector>

#include <sys/resource.h>

#include "libhmsbeagle/beagle.h"
#include <libpll/pll.h>

#include "jc69_model.h"
#include "gy94_model.h"

/* one rate category of rate 1 (no Gamma rate heterogeneity); its rate and
   weight are still set explicitly in both libraries */
#define CATS 1
static const double CAT_ONE[CATS] = { 1.0 };

// Options

struct Options {
    std::string lib;              /* "beagle" or "pll" (required) */
    std::string model = "jc69";   /* "jc69" or "gy94" */
    std::string scaling = "none"; /* "none" or "scaled" */
    int taxa = 128;
    int sites = -1;               /* -1: the model's default */
    int reps = 100;               /* timed traversals per run */
    unsigned int seed = 1;
};

static void usage(const char * prog)
{
    fprintf(stderr,
            "Usage: %s --lib beagle|pll [--model jc69|gy94] [--scaling none|scaled]\n"
            "          [--taxa N] [--sites N (default 1024 jc69, 256 gy94)]\n"
            "          [--reps N] [--seed N]\n", prog);
    exit(1);
}

static Options parse_args(int argc, char ** argv)
{
    Options o;
    for (int i = 1; i < argc; ++i) {
        const char * a = argv[i];
        bool has_val = (i + 1 < argc);
        if      (!strcmp(a, "--lib")        && has_val) o.lib = argv[++i];
        else if (!strcmp(a, "--model")      && has_val) o.model = argv[++i];
        else if (!strcmp(a, "--scaling")    && has_val) o.scaling = argv[++i];
        else if (!strcmp(a, "--taxa")       && has_val) o.taxa = atoi(argv[++i]);
        else if (!strcmp(a, "--sites")      && has_val) o.sites = atoi(argv[++i]);
        else if (!strcmp(a, "--reps")       && has_val) o.reps = atoi(argv[++i]);
        else if (!strcmp(a, "--seed")       && has_val) o.seed = (unsigned) strtoul(argv[++i], NULL, 10);
        else usage(argv[0]);
    }
    if (o.sites == -1)
        o.sites = (o.model == "gy94") ? 256 : 1024;
    if ((o.lib != "beagle" && o.lib != "pll") ||
        (o.model != "jc69" && o.model != "gy94") ||
        (o.scaling != "none" && o.scaling != "scaled") ||
        o.taxa < 2 || o.sites < 1 || o.reps < 1)
        usage(argv[0]);
    return o;
}

// Models: constants generated by jc69_model.R and gy94_model.R

#define JC69_STATES 4
#define GY94_STATES 61

// the build fails if a generated header's array has the wrong number of entries
static_assert(sizeof(JC69_EXCH) / sizeof(double) == JC69_STATES * (JC69_STATES - 1) / 2,
              "jc69_model.h: JC69_EXCH must have S(S-1)/2 entries");
static_assert(sizeof(JC69_EVAL) / sizeof(double) == JC69_STATES,
              "jc69_model.h: JC69_EVAL must have S entries");
static_assert(sizeof(JC69_EVEC) / sizeof(double) == JC69_STATES * JC69_STATES,
              "jc69_model.h: JC69_EVEC must have S*S entries");
static_assert(sizeof(GY94_EXCH) / sizeof(double) == GY94_STATES * (GY94_STATES - 1) / 2,
              "gy94_model.h: GY94_EXCH must have S(S-1)/2 entries");
static_assert(sizeof(GY94_EVAL) / sizeof(double) == GY94_STATES,
              "gy94_model.h: GY94_EVAL must have S entries");
static_assert(sizeof(GY94_EVEC) / sizeof(double) == GY94_STATES * GY94_STATES,
              "gy94_model.h: GY94_EVEC must have S*S entries");

struct Model {
    std::string label;                        /* for the header line */
    int states;
    std::vector<double> freqs;
    std::vector<double> exch;                 /* libpll: upper triangle row-major */
    std::vector<double> evec, ivec, eval;     /* BEAGLE: Q = V diag(eval) V^-1, row-major */
    std::string alphabet;                     /* libpll tip character of each state */
    pll_state_t tip_map[256];                 /* libpll character -> state bits */
    unsigned int pll_attrib;
    std::string pll_impl;                     /* CSV impl column for libpll */
    std::string csv_extra_hdr, csv_extra_val; /* model columns after cats */
};

static Model make_model(int states, const double * exch, const double * eval,
                        const double * evec)
{
    Model m;
    m.states = states;
    m.freqs.assign(states, 1.0 / states);
    m.exch.assign(exch, exch + states * (states - 1) / 2);
    m.eval.assign(eval, eval + states);
    m.evec.assign(evec, evec + states * states);
    m.ivec.resize(states * states);           /* Q symmetric, V orthogonal: V^-1 = V^T */
    for (int i = 0; i < states; ++i)
        for (int j = 0; j < states; ++j)
            m.ivec[i * states + j] = evec[j * states + i];
    return m;
}

static Model load_jc69()
{
    Model m = make_model(JC69_STATES, JC69_EXCH, JC69_EVAL, JC69_EVEC);
    m.label = "JC69";
    m.alphabet = "ACGT";
    for (int i = 0; i < 256; ++i)
        m.tip_map[i] = pll_map_nt[i];
    m.pll_attrib = PLL_ATTRIB_ARCH_SSE | PLL_ATTRIB_PATTERN_TIP;
    m.pll_impl = "libpll-sse+pattern_tip";
    return m;
}

static Model load_gy94()
{
    Model m = make_model(GY94_STATES, GY94_EXCH, GY94_EVAL, GY94_EVEC);
    char buf[64];
    snprintf(buf, sizeof buf, "GY94(kappa=%g,omega=%g)", GY94_KAPPA, GY94_OMEGA);
    m.label = buf;
    /* codon k <-> byte '0'+k ('0'..'l'); every other byte is illegal (0) */
    for (int i = 0; i < 256; ++i)
        m.tip_map[i] = 0;
    for (int k = 0; k < GY94_STATES; ++k) {
        m.alphabet += (char) ('0' + k);
        m.tip_map['0' + k] = (pll_state_t) 1 << k;
    }
    m.pll_attrib = PLL_ATTRIB_ARCH_SSE;       /* no PATTERN_TIP: see the header comment */
    m.pll_impl = "libpll-sse";
    m.csv_extra_hdr = ",kappa,omega";
    snprintf(buf, sizeof buf, ",%g,%g", GY94_KAPPA, GY94_OMEGA);
    m.csv_extra_val = buf;
    return m;
}

// Tree and data

struct Op { int parent, child1, child2; };

struct Data {
    int taxa, sites, root;
    std::vector< std::vector<int> > states;   /* [tip][site], 0..states-1 */
    std::vector<double> edge_lengths;         /* [child node], 2N-2 entries */
    std::vector<Op> ops;                      /* post-order, ops[k].parent == N+k */
    Model model;
};

static Data make_data(const Options & o)
{
    Data d;
    d.taxa = o.taxa;
    d.sites = o.sites;
    d.model = (o.model == "gy94") ? load_gy94() : load_jc69();
    const int N = d.taxa;

    std::mt19937 rng(o.seed);

    /* draw order: tip states (tip-major), edge lengths, topology */
    std::uniform_int_distribution<int> state(0, d.model.states - 1);
    d.states.assign(N, std::vector<int>(d.sites));
    for (int t = 0; t < N; ++t)
        for (int s = 0; s < d.sites; ++s)
            d.states[t][s] = state(rng);

    std::uniform_real_distribution<double> length(0.01, 1.0);
    d.edge_lengths.resize(2 * N - 2);
    for (double & b : d.edge_lengths)
        b = length(rng);

    /* random rooted topology: join two random active nodes until one is left */
    std::vector<int> active(N);
    for (int t = 0; t < N; ++t)
        active[t] = t;
    for (int k = 0; k < N - 1; ++k) {
        int i = std::uniform_int_distribution<int>(0, (int) active.size() - 1)(rng);
        int a = active[i];
        active.erase(active.begin() + i);
        int j = std::uniform_int_distribution<int>(0, (int) active.size() - 1)(rng);
        int b = active[j];
        active.erase(active.begin() + j);
        d.ops.push_back({N + k, a, b});
        active.push_back(N + k);
    }
    d.root = 2 * N - 2;
    return d;
}

// Timing

typedef std::chrono::steady_clock Clock;

static double us_between(Clock::time_point a, Clock::time_point b)
{
    return std::chrono::duration<double, std::micro>(b - a).count();
}

static double best(const std::vector<double> & v) { return *std::min_element(v.begin(), v.end()); }

static double median(std::vector<double> v)
{
    std::sort(v.begin(), v.end());
    size_t n = v.size();
    return (n % 2) ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

struct Result {
    std::string impl;
    std::vector<double> partials, root, core;   /* microseconds */
};

/* Each library provides partials() and root(double *); its init() has
   already built the transition matrices. Runs exactly o.reps traversals, all
   timed (no warm-up); the root lnL is computed but discarded. */
template <class Lib>
static void time_loop(Lib & lib, const Options & o, Result & r)
{
    for (int rep = 0; rep < o.reps; ++rep) {
        double lnl = 0.0;
        Clock::time_point t0 = Clock::now();
        lib.partials();
        Clock::time_point t1 = Clock::now();
        lib.root(&lnl);
        Clock::time_point t2 = Clock::now();

        r.partials.push_back(us_between(t0, t1));
        r.root.push_back(us_between(t1, t2));
        r.core.push_back(us_between(t0, t2));
    }
}

// BEAGLE

struct BeagleLib {
    const Data & d;
    bool scaled;
    int inst = -1;
    int N, edges, internals;
    int cum_index = BEAGLE_OP_NONE;           /* cumulative scale buffer */
    std::vector<int> matrix_indices;
    std::vector<BeagleOperation> ops;

    BeagleLib(const Data & data, bool s) : d(data), scaled(s)
    {
        N = d.taxa;
        edges = 2 * N - 2;
        internals = N - 1;
    }

    ~BeagleLib() { if (inst >= 0) beagleFinalizeInstance(inst); }

    bool init(Result & r)
    {
        /* single-threaded SSE is required, so BEAGLE cannot fall back to
           the AVX, scalar or threaded implementations */
        long long pref = BEAGLE_FLAG_THREADING_NONE | BEAGLE_FLAG_VECTOR_SSE;
        long long req  = BEAGLE_FLAG_PROCESSOR_CPU | BEAGLE_FLAG_PRECISION_DOUBLE |
                         BEAGLE_FLAG_VECTOR_SSE | BEAGLE_FLAG_THREADING_NONE |
                         BEAGLE_FLAG_EIGEN_REAL | BEAGLE_FLAG_INVEVEC_STANDARD |
                         (scaled ? (BEAGLE_FLAG_SCALING_MANUAL | BEAGLE_FLAG_SCALERS_RAW) : 0);

        int resource = 0;   /* CPU */
        BeagleInstanceDetails details;
        inst = beagleCreateInstance(N, internals, N, d.model.states, d.sites,
                                    1,                                /* eigen buffers */
                                    edges,                            /* matrix buffers */
                                    CATS,
                                    scaled ? internals + 1 : 0,       /* + cumulative */
                                    &resource, 1, pref, req, &details);
        if (inst < 0) {
            fprintf(stderr, "beagleCreateInstance failed (%d)\n", inst);
            return false;
        }
        r.impl = details.implName;
        printf("BEAGLE: %s on %s\n", details.implName, details.resourceName);
        if (!(details.flags & BEAGLE_FLAG_VECTOR_SSE) ||
            (details.flags & (BEAGLE_FLAG_VECTOR_AVX | BEAGLE_FLAG_THREADING_CPP |
                              BEAGLE_FLAG_THREADING_OPENMP))) {
            fprintf(stderr, "BEAGLE did not give a single-threaded SSE instance\n");
            return false;
        }

        for (int t = 0; t < N; ++t)
            beagleSetTipStates(inst, t, d.states[t].data());
        std::vector<double> pattern_weights(d.sites, 1.0);
        beagleSetPatternWeights(inst, pattern_weights.data());
        beagleSetStateFrequencies(inst, 0, d.model.freqs.data());
        beagleSetCategoryRates(inst, CAT_ONE);
        beagleSetCategoryWeights(inst, 0, CAT_ONE);
        beagleSetEigenDecomposition(inst, 0, d.model.evec.data(),
                                    d.model.ivec.data(), d.model.eval.data());

        matrix_indices.resize(edges);
        for (int e = 0; e < edges; ++e)
            matrix_indices[e] = e;
        tmats();

        ops.resize(internals);
        for (int k = 0; k < internals; ++k) {
            BeagleOperation & op = ops[k];
            op.destinationPartials    = d.ops[k].parent;
            op.destinationScaleWrite  = scaled ? k : BEAGLE_OP_NONE;
            op.destinationScaleRead   = BEAGLE_OP_NONE;
            op.child1Partials         = d.ops[k].child1;
            op.child1TransitionMatrix = d.ops[k].child1;
            op.child2Partials         = d.ops[k].child2;
            op.child2TransitionMatrix = d.ops[k].child2;
        }

        if (scaled) {
            /* dynamic scaling: compute and accumulate the factors once, then
               have every later traversal re-apply them */
            std::vector<int> scale_indices(internals);
            for (int k = 0; k < internals; ++k)
                scale_indices[k] = k;
            cum_index = internals;
            partials();
            beagleResetScaleFactors(inst, cum_index);
            beagleAccumulateScaleFactors(inst, scale_indices.data(), internals, cum_index);
            for (int k = 0; k < internals; ++k) {
                ops[k].destinationScaleWrite = BEAGLE_OP_NONE;
                ops[k].destinationScaleRead  = k;
            }
        }
        return true;
    }

    void tmats()
    {
        beagleUpdateTransitionMatrices(inst, 0, matrix_indices.data(), NULL, NULL,
                                       d.edge_lengths.data(), edges);
    }

    void partials() { beagleUpdatePartials(inst, ops.data(), internals, BEAGLE_OP_NONE); }

    void root(double * lnl)
    {
        const int root_index = d.root, weights_index = 0, freqs_index = 0;
        beagleCalculateRootLogLikelihoods(inst, &root_index, &weights_index,
                                          &freqs_index, &cum_index, 1, lnl);
    }
};

// libpll

struct PllLib {
    const Data & d;
    bool scaled;
    pll_partition_t * p = NULL;
    int N, edges, internals;
    std::vector<unsigned int> params_indices, matrix_indices;
    std::vector<pll_operation_t> ops;

    PllLib(const Data & data, bool s) : d(data), scaled(s)
    {
        N = d.taxa;
        edges = 2 * N - 2;
        internals = N - 1;
    }

    ~PllLib() { if (p) pll_partition_destroy(p); }

    /* one per-site scaler per internal node (per-rate scalers are not used:
       libpll's root lnL reads them as per-site and returns a wrong value) */
    int scaler_of(int node) const
    {
        return (scaled && node >= N) ? node - N : PLL_SCALE_BUFFER_NONE;
    }

    bool init(Result & r)
    {
        /* SSE kernels; libpll-2 is single-threaded */
        p = pll_partition_create(N, internals, d.model.states, d.sites,
                                 1,                       /* rate matrices */
                                 edges,                   /* P-matrices */
                                 CATS,
                                 scaled ? internals : 0,  /* scale buffers */
                                 d.model.pll_attrib);
        if (!p) {
            fprintf(stderr, "pll_partition_create failed: %s\n", pll_errmsg);
            return false;
        }
        r.impl = d.model.pll_impl;
        printf("libpll: %s (states_padded=%u)\n", r.impl.c_str(), p->states_padded);

        std::string seq(d.sites, d.model.alphabet[0]);
        for (int t = 0; t < N; ++t) {
            for (int s = 0; s < d.sites; ++s)
                seq[s] = d.model.alphabet[d.states[t][s]];
            if (pll_set_tip_states(p, t, d.model.tip_map, seq.c_str()) != PLL_SUCCESS) {
                fprintf(stderr, "pll_set_tip_states failed: %s\n", pll_errmsg);
                return false;
            }
        }

        /* libpll builds, normalizes and decomposes Q itself */
        pll_set_frequencies(p, 0, d.model.freqs.data());
        pll_set_subst_params(p, 0, d.model.exch.data());
        pll_set_category_rates(p, CAT_ONE);
        pll_set_category_weights(p, CAT_ONE);

        params_indices.assign(CATS, 0);     /* the category uses model 0 */
        matrix_indices.resize(edges);
        for (int e = 0; e < edges; ++e)
            matrix_indices[e] = e;

        ops.resize(internals);
        for (int k = 0; k < internals; ++k) {
            pll_operation_t & op = ops[k];
            op.parent_clv_index    = d.ops[k].parent;
            op.parent_scaler_index = scaler_of(d.ops[k].parent);
            op.child1_clv_index    = d.ops[k].child1;
            op.child1_matrix_index = d.ops[k].child1;
            op.child1_scaler_index = scaler_of(d.ops[k].child1);
            op.child2_clv_index    = d.ops[k].child2;
            op.child2_matrix_index = d.ops[k].child2;
            op.child2_scaler_index = scaler_of(d.ops[k].child2);
        }
        tmats();   /* also does libpll's one eigendecomposition */
        return true;
    }

    void tmats()
    {
        pll_update_prob_matrices(p, params_indices.data(), matrix_indices.data(),
                                 d.edge_lengths.data(), edges);
    }

    /* threshold rescaling happens inside the kernels */
    void partials() { pll_update_partials(p, ops.data(), internals); }

    void root(double * lnl)
    {
        *lnl = pll_compute_root_loglikelihood(p, d.root, scaler_of(d.root),
                                              params_indices.data(), NULL);
    }
};

// Main

static double peak_rss_mb()
{
    struct rusage ru;
    getrusage(RUSAGE_SELF, &ru);
    return ru.ru_maxrss / 1024.0;   /* kilobytes on Linux */
}

template <class Lib>
static bool run(const Data & d, const Options & o, Result & r)
{
    Lib lib(d, o.scaling == "scaled");
    if (!lib.init(r))
        return false;
    time_loop(lib, o, r);
    return true;
}

int main(int argc, char ** argv)
{
    Options o = parse_args(argc, argv);
    Data d = make_data(o);
    const Model & m = d.model;

    printf("random rooted tree | taxa=%d | %s | sites=%d | seed=%u | lib=%s | scaling=%s\n",
           d.taxa, m.label.c_str(), d.sites, o.seed, o.lib.c_str(), o.scaling.c_str());

    Result r;
    bool ok = (o.lib == "beagle") ? run<BeagleLib>(d, o, r) : run<PllLib>(d, o, r);
    if (!ok)
        return 1;
    double rss = peak_rss_mb();

    const double partials_entries = (double) (d.taxa - 1) * d.sites * CATS * m.states;
    const double core_best = best(r.core);
    const double partials_entries_per_s = partials_entries / (core_best * 1e-6);
    const int reps = (int) r.core.size();

    printf("\nTimes in microseconds over %d reps\n", reps);
    printf("  %-10s %12s %12s\n", "stage", "best", "median");
    printf("  %-10s %12.2f %12.2f\n", "partials", best(r.partials), median(r.partials));
    printf("  %-10s %12.2f %12.2f\n", "rootLnL", best(r.root), median(r.root));
    printf("  %-10s %12.2f %12.2f\n", "core", core_best, median(r.core));
    printf("Post-order partials entries/s (best core): %.4e\n", partials_entries_per_s);
    printf("peak RSS: %.1f MB\n", rss);

    printf("\nCSV,lib,impl,arch,scaling,taxa,sites,cats%s,reps,partials_best,root_best,"
           "core_best,core_median,partials_entries_per_s,peak_rss_mb\n",
           m.csv_extra_hdr.c_str());
    printf("CSV,%s,%s,sse,%s,%d,%d,%d%s,%d,%.3f,%.3f,%.3f,%.3f,%.6e,%.1f\n",
           o.lib.c_str(), r.impl.c_str(), o.scaling.c_str(), d.taxa, d.sites, CATS,
           m.csv_extra_val.c_str(), reps, best(r.partials), best(r.root), core_best,
           median(r.core), partials_entries_per_s, rss);
    return 0;
}
