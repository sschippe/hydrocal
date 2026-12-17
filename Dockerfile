# hydrocal container image
#
#   docker build -t hydrocal .
#   docker run --rm -i hydrocal < input.hcin
#
# Contains the CLI (hydrocal) and the GUI (hydrocalGUI, needs an X
# display). The test suite runs as part of the image build, so a
# successful build is a verified build.
#
# Base choice: Debian stable (trixie). Its package set (FLINT 3.1,
# FLTK 1.4 + fluid) is the combination the full test suite is verified
# against. Ubuntu 24.04's FLINT 3.0.1 package does not link (the
# arb/acb/arf symbols are missing from its libflint), and FLINT is
# mandatory for the DiracRR cross sections at full precision.
FROM debian:trixie
ENV DEBIAN_FRONTEND=noninteractive

# Build dependencies: CMake, g++ (OpenMP via libgomp), FLINT (exact
# 1F1/2F1 engines -- mandatory for DiracRR precision), Boost (headers),
# FLTK + fluid + Cairo for the GUI.
# The update+install is retried so a transient apt list/mirror desync
# (404 on a just-superseded .deb) self-heals by refreshing the list.
RUN set -ex; \
    ok=0; \
    for i in 1 2 3 4 5; do \
        if apt-get update \
            && apt-get install -y --no-install-recommends \
                build-essential \
                cmake \
                g++ \
                libboost-dev \
                libflint-dev \
                libfltk1.4-dev \
                fluid \
                libcairo2-dev; \
        then ok=1; break; fi; \
        echo "apt failed (attempt $i), refreshing list and retrying"; \
        sleep 5; \
    done; \
    [ "$ok" = "1" ]; \
    rm -rf /var/lib/apt/lists/*

WORKDIR /opt/hydrocal
COPY . .

# Build and run the reference test suite (CI-style verification). The
# GUI is installed only when it was actually built (see the CMakeLists
# note on the Ubuntu fluid package split).
RUN cmake -B build -S . -DCMAKE_BUILD_TYPE=Release \
    && cmake --build build -j"$(nproc)" \
    && ctest --test-dir build --output-on-failure \
    && install -m 0755 build/hydrocal /usr/local/bin/ \
    && { [ -f build/hydrocalGUI ] \
         && install -m 0755 build/hydrocalGUI /usr/local/bin/ \
         || echo "GUI not available on this base -- CLI-only image"; } \
    && rm -rf build /var/lib/apt/lists/*

# Run as an unprivileged user; the CLI needs no display, the GUI (when
# present) wants an X server (e.g. docker run ... -v /tmp/.X11-unix:/tmp/.X11-unix).
RUN useradd -m -s /bin/bash user
USER user
WORKDIR /home/user
ENTRYPOINT ["hydrocal"]
