# hydrocal container image
#
#   docker build -t hydrocal .
#   docker run --rm -i hydrocal < input.hcin
#
# Contains the CLI (hydrocal) and the GUI (hydrocalGUI, needs an X
# display). The test suite runs as part of the image build, so a
# successful build is a verified build.
FROM ubuntu:24.04
ENV DEBIAN_FRONTEND=noninteractive

# Build dependencies: CMake, g++ (OpenMP via libgomp), FLINT, Boost
# (headers), FLTK + Cairo for the GUI.
RUN apt-get update \
    && apt-get install -y --no-install-recommends \
        build-essential \
        cmake \
        g++ \
        libboost-dev \
        libflint-dev \
        libfltk1.3-dev \
        libcairo2-dev \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /opt/hydrocal
COPY . .

# Build and run the reference test suite (CI-style verification).
RUN cmake -B build -S . -DCMAKE_BUILD_TYPE=Release \
    && cmake --build build -j"$(nproc)" \
    && ctest --test-dir build --output-on-failure \
    && install -m 0755 build/hydrocal build/hydrocalGUI /usr/local/bin/ \
    && rm -rf build /var/lib/apt/lists/*

# Run as an unprivileged user; the CLI needs no display, the GUI wants
# an X server (e.g. docker run ... -v /tmp/.X11-unix:/tmp/.X11-unix).
RUN useradd -m -s /bin/bash user
USER user
WORKDIR /home/user
ENTRYPOINT ["hydrocal"]
