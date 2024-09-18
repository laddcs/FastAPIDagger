FROM ubuntu:22.04

WORKDIR /code

# Install basic packages
RUN apt-get update && apt-get install -y \
    software-properties-common \
    wget \
    git \
    build-essential \
    nano \
    cmake \
    g++-13 \
    libblas-dev \
    liblapack-dev \
    libopenmpi-dev \
    curl \
    && apt-get clean

# Install CMake (latest version from the official website)
RUN wget https://github.com/Kitware/CMake/releases/download/v3.27.5/cmake-3.27.5-linux-x86_64.sh \
    && chmod +x cmake-3.27.5-linux-x86_64.sh \
    && mkdir /opt/cmake \
    && sh cmake-3.27.5-linux-x86_64.sh --skip-license --prefix=/opt/cmake \
    && ln -s /opt/cmake/bin/cmake /usr/local/bin/cmake
   
RUN add-apt-repository ppa:ubuntu-toolchain-r/test -y \
    && apt-get update
    
RUN apt-get install -y gcc-13 g++-13

# Set GCC 13 as the default
RUN update-alternatives --install /usr/bin/gcc gcc /usr/bin/gcc-13 60 \
    && update-alternatives --install /usr/bin/g++ g++ /usr/bin/g++-13 60

# Install Boost (latest version)
RUN wget https://boostorg.jfrog.io/artifactory/main/release/1.82.0/source/boost_1_82_0.tar.gz \
    && tar xzvf boost_1_82_0.tar.gz \
    && cd boost_1_82_0 \
    && ./bootstrap.sh --prefix=/usr/local \
    && ./b2 -j$(nproc) install

# Install oneTBB from source (latest)
RUN git clone https://github.com/oneapi-src/oneTBB.git \
    && cd oneTBB \
    && mkdir build && cd build \
    && cmake .. \
    && make -j$(nproc) \
    && make install

# Install SUNDIALS from source (latest)

RUN wget https://github.com/LLNL/sundials/releases/download/v7.1.1/sundials-7.1.1.tar.gz \
    && tar xzvf sundials-7.1.1.tar.gz \
    && cd sundials-7.1.1 \
    && mkdir build && cd build \
    && cmake .. -DCMAKE_INSTALL_PREFIX=/usr/local \
    && make -j$(nproc) \
    && make install

COPY ./app /code/app
COPY ./cert.pem /code/cert.pem
COPY ./key.pem /code/key.pem
# Set working directory
#WORKDIR /app
WORKDIR /code/app/AMC_C++/build

# Run CMake to configure the project, then build it with Make
RUN cmake .. && make -j8
# Expose the port the app runs on
EXPOSE 443

# Start the FastAPI application with SSL
CMD ["uvicorn", "app.main:app", "--host", "0.0.0.0", "--port", "443", "--ssl-keyfile", "/code/key.pem", "--ssl-certfile", "/code/cert.pem"]

