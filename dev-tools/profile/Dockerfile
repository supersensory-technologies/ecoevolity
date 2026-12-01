# phycoeval built from one commit with the release recipe (static, threads,
# RelWithDebInfo, so symbols are kept), plus Linux perf. Built and run by
# profile-phycoeval.sh, which makes the build context: an export of the commit
# (git archive); see that script.
FROM ubuntu:22.04 AS build
# Extra compiler flags appended to the release flags (e.g. -march=x86-64-v3), for
# experiments; empty builds exactly the release recipe.
ARG EXTRA_FLAGS=""
RUN apt-get update \
 && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends build-essential gcc-12 g++-12 cmake git perl ca-certificates \
 && rm -rf /var/lib/apt/lists/*
ENV CC=gcc-12 CXX=g++-12
COPY . /src
WORKDIR /src
RUN if [ -n "$EXTRA_FLAGS" ]; then \
        sed -i "s|set(CMAKE_CXX_FLAGS_RELEASE \"-O3 -DNDEBUG\")|set(CMAKE_CXX_FLAGS_RELEASE \"-O3 -DNDEBUG $EXTRA_FLAGS\")|" CMakeLists.txt \
        && grep -q -F -- "$EXTRA_FLAGS" CMakeLists.txt; \
    fi \
 && ./build.sh --static --threads --prefix /opt/ecoevolity --build-type relwithdebinfo -j 8

# perf's user space should match the host kernel's major version; trixie's
# linux-perf is 6.12 (Debian 13). Change the base image for another kernel.
FROM debian:trixie-slim
RUN apt-get update \
 && apt-get install -y --no-install-recommends linux-perf procps \
 && rm -rf /var/lib/apt/lists/*
COPY --from=build /opt/ecoevolity/bin/phycoeval /usr/local/bin/phycoeval
WORKDIR /w
