# syntax=docker/dockerfile:1
FROM mambaorg/micromamba:2.3.1-ubuntu24.04
USER root

ARG GMX_VERSION=2026.3

RUN rm -rf /var/lib/apt/lists/* && \
    apt-get update -o Acquire::Retries=5 && \
    apt-get install -y --no-install-recommends \
        build-essential \
        curl \
        wget \
        nano \
        git \
        gcc \
        cmake \
        libopenmpi-dev \
        ca-certificates \
        openmpi-bin && \
    rm -rf /var/lib/apt/lists/*

COPY ./app /home/gromacs
COPY ./run.sh /home/gromacs/run.sh
RUN chmod +x /home/gromacs/run.sh

USER $MAMBA_USER
#Softaware Compilation
WORKDIR /home/gromacs/app/install

#GROMACS
#Downaload and unpack 
RUN wget -O ./gromacs.tar.gz "https://ftp.gromacs.org/gromacs/gromacs-$GMX_VERSION.tar.gz"
RUN mkdir ./gromacs_src
RUN tar xfz ./gromacs.tar.gz -C ./gromacs_src
RUN mv ./gromacs_src/gromacs-$GMX_VERSION ./gromacs_src/gromacs

#Install (Takes some time)
WORKDIR /home/gromacs/app/install/gromacs_src/gromacs
RUN mkdir ./build 
WORKDIR /home/gromacs/app/install/gromacs_src/gromacs/build
RUN cmake .. -DGMX_BUILD_OWN_FFTW=ON -DREGRESSIONTEST_DOWNLOAD=ON -DGMX_MPI=OFF -DGMX_OPENMP=ON -DGMXAPI=ON -DBUILD_SHARED_LIBS=ON
RUN make
RUN make check

USER root
RUN make install
RUN source /usr/local/gromacs/bin/GMXRC
USER $MAMBA_USER
#flush installation dir
RUN rm -rf /home/gromacs/app/install/gromacs_src 

#create env vars
ENV APP_PATH=/home/gromacs
ENV SHARE_FILE_PATH=/home/shared_files
ENV SCRIPT_PATH=/home/gromacs/scripts
ENV PATH="/usr/local/gromacs/bin:${PATH}"
ENV gmxapi_ROOT=/usr/local/gromacs

RUN source /usr/local/gromacs/bin/GMXRC

RUN micromamba create -n conda_lock  conda-lock
RUN micromamba create -n openmm -f /home/gromacs/env/openmm.yml

WORKDIR /home/gromacs
#ENTRYPOINT ["/bin/bash /home/gromacs/run.sh"] 
CMD ["/bin/bash"]     