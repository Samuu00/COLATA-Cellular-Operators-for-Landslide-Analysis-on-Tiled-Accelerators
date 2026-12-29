# Un solo file, tre stage:
#   dev   — ambiente di sviluppo: GCC, CMake, Ninja, OpenMPI, toolkit CUDA (compila anche senza GPU)
#   build — compila e prova: preset CPU con ctest, preset CUDA solo build (è anche il controllo della CI)
#   run   — immagine di esecuzione per il cloud: solo il binario e le librerie di runtime
# Uso: docker build -f docker/Dockerfile --target <stage> -t colata-<stage> .
ARG CUDA_VERSION=13.3.1

# Architettura della GPU di destinazione: 80 = A100, 89 = L4 / RTX 40 (--build-arg CUDA_ARCH=89).
ARG CUDA_ARCH=80

FROM nvidia/cuda:${CUDA_VERSION}-devel-ubuntu24.04 AS dev
RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential cmake ninja-build git ca-certificates \
        openmpi-bin libopenmpi-dev python3-numpy \
    && rm -rf /var/lib/apt/lists/*
# Utente non root (l'utente "ubuntu" della base 24.04): OpenMPI rifiuta root senza variabili apposite.
USER ubuntu
WORKDIR /src

FROM dev AS build
ARG CUDA_ARCH
COPY --chown=ubuntu:ubuntu . /src
RUN cmake --preset cpu-release && cmake --build --preset cpu-release && ctest --preset cpu-release \
 && cmake --preset cuda-release -DCMAKE_CUDA_ARCHITECTURES=${CUDA_ARCH} && cmake --build --preset cuda-release \
 && cmake --preset cuda-verify -DCMAKE_CUDA_ARCHITECTURES=${CUDA_ARCH} && cmake --build --preset cuda-verify

FROM nvidia/cuda:${CUDA_VERSION}-runtime-ubuntu24.04 AS run
RUN apt-get update && apt-get install -y --no-install-recommends openmpi-bin libgomp1 \
    && rm -rf /var/lib/apt/lists/*
COPY --from=build /src/build/cuda-release/colata /usr/local/bin/colata
COPY --from=build /src/build/cuda-verify/colata /usr/local/bin/colata-verify
USER ubuntu
WORKDIR /work
ENTRYPOINT ["colata"]
