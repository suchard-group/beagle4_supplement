FROM ubuntu:26.04

ENV DEBIAN_FRONTEND=noninteractive

# Build dependencies for libpll-2 (autotools, flex, bison) and BEAGLE (cmake, JDK for JNI bindings)
RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential \
        ca-certificates \
        git \
        flex \
        bison \
        autoconf \
        automake \
        libtool \
        cmake \
        default-jdk \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /opt/src

# libpll-2
RUN git clone https://github.com/xflouris/libpll-2 \
    && cd libpll-2 \
    && ./autogen.sh \
    && ./configure \
    && make -j"$(nproc)" \
    && make install

# BEAGLE (CPU only, no CUDA/OpenCL)
RUN git clone https://github.com/beagle-dev/beagle-lib.git \
    && mkdir -p beagle-lib/build \
    && cd beagle-lib/build \
    && cmake -DBUILD_CUDA=OFF -DBUILD_OPENCL=OFF .. \
    && make -j"$(nproc)" \
    && make install

# Refresh shared library cache so libpll and libhmsbeagle in /usr/local/lib are found
RUN ldconfig

WORKDIR /data
