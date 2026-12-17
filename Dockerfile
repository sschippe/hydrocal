# hydrocal container image
#
#   docker build -t hydrocal .
#   docker run --rm -i hydrocal < input.hcin
#
# Contains the CLI (hydrocal); the GUI (hydrocalGUI, needs an X display)
# is installed when the base distribution's FLTK packaging allows it
# (on Ubuntu 24.04 the fluid binary is missing, so the image is
# CLI-only). The test suite runs as part of the image build, so a
# successful build is a verified build.
FROM ubuntu:24.04
ENV DEBIAN_FRONTEND=noninteractive

# Build dependencies: CMake, g++ (OpenMP via libgomp), FLINT, Boost
# (headers), FLTK + Cairo for the optional GUI.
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
                libfltk1.3-dev \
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
