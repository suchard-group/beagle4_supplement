## Benchmark post-order traversals in BEAGLE vs libpll-2

To run, from this directory:

```
# Build the image (installs libpll-2 and BEAGLE)
docker build -t pll-beagle:latest .

# Mount the current directory at /data, build the benchmark, then run the sweep
docker run --rm -v "$PWD":/data -w /data pll-beagle:latest \
    bash -c "make && ./run_sweep.sh"
```

Results are written to `results/` in this directory.
