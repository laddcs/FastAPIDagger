# Use an official Python runtime as a parent image
FROM ubuntu:22.04

ENV DEBIAN_FRONTEND=noninteractive
# Set the working directory in the container
WORKDIR /code

# Install necessary system dependencies including Boost
RUN apt-get update && apt-get install -y \
    software-properties-common \
    gfortran \
    wget \
    git \
    libopenblas-dev \
    libfftw3-dev \
    curl \
    gnupg2 \
    nano \
    apt-transport-https \
    unixodbc-dev \
    libboost-all-dev \
    cmake \
    build-essential \
    libtbb-dev \
    python3-apt \
    libssl-dev \
    pkg-config \
    libfftw3-dev \
    && add-apt-repository ppa:deadsnakes/ppa \
    && add-apt-repository ppa:ubuntu-toolchain-r/test -y \
    && apt-get update \
    && apt-get install -y python3.8 python3.8-dev \
    && update-alternatives --install /usr/bin/python3 python3 /usr/bin/python3.8 1 \
    && update-alternatives --install /usr/bin/python python /usr/bin/python3.8 1 \
    && apt-get install -y python3.8-venv python3.8-distutils \
    && curl https://bootstrap.pypa.io/get-pip.py -o get-pip.py \
    && python3.8 get-pip.py && rm get-pip.py

# Add Microsoft repository and install msodbcsql18 driver
RUN curl https://packages.microsoft.com/keys/microsoft.asc | tee /etc/apt/trusted.gpg.d/microsoft.asc && \
    curl https://packages.microsoft.com/config/ubuntu/$(lsb_release -rs)/prod.list | tee /etc/apt/sources.list.d/mssql-release.list && \
    apt-get update && \
    ACCEPT_EULA=Y apt-get install -y msodbcsql18

# Upgrade pip and install Jupyter
RUN pip3 install --no-cache-dir --upgrade pip
RUN pip3 install --no-cache-dir jupyter
RUN pip install numpy

# Copy the requirements file
COPY ./requirements.txt /code/requirements.txt

# Install Python dependencies
RUN pip install --no-cache-dir --upgrade -r requirements.txt

#RUN wget https://github.com/Kitware/CMake/releases/download/v3.27.5/cmake-3.27.5-linux-x86_64.sh \
#    && chmod +x cmake-3.27.5-linux-x86_64.sh \
#    && mkdir /opt/cmake \
#    && sh cmake-3.27.5-linux-x86_64.sh --skip-license --prefix=/opt/cmake \
#    && ln -s /opt/cmake/bin/cmake /usr/local/bin/cmake

# Add the latest GCC version repository
#RUN add-apt-repository ppa:ubuntu-toolchain-r/test -y \
#    && apt-get update

# Install GCC 13 and set it as default
#RUN apt-get install -y gcc-13 g++-13 \
#    && update-alternatives --install /usr/bin/gcc gcc /usr/bin/gcc-13 60 \
#    && update-alternatives --install /usr/bin/g++ g++ /usr/bin/g++-13 60

# Install Boost (latest version)
#RUN wget https://boostorg.jfrog.io/artifactory/main/release/1.82.0/source/boost_1_82_0.tar.gz \
#    && tar xzvf boost_1_82_0.tar.gz \
#    && cd boost_1_82_0 \
#    && ./bootstrap.sh --prefix=/usr/local \
#    && ./b2 -j$(nproc) install

# Install SUNDIALS from source (latest)
#RUN wget https://github.com/LLNL/sundials/releases/download/v7.1.1/sundials-7.1.1.tar.gz \
#    && tar xzvf sundials-7.1.1.tar.gz \
#    && cd sundials-7.1.1 \
#    && mkdir build && cd build \
#    && cmake .. -DCMAKE_INSTALL_PREFIX=/usr/local \
#    && make -j$(nproc) \
#    && make install

# Copy the application code and other necessary files into the container
COPY ./app /code/app
COPY ./cert.pem /code/cert.pem
COPY ./key.pem /code/key.pem

# Set the working directory to the build folder of the C++ project
#WORKDIR /code/app/AMC_C++/build

# Run CMake to configure the project, then build it with Make
#RUN cmake .. && make -j8

# Set the working directory to the code directory
WORKDIR /code

# Expose the port the app runs on
EXPOSE 443

# Clean up to reduce image size
RUN apt-get clean && rm -rf /var/lib/apt/lists/*

# Start the FastAPI application with SSL
CMD ["uvicorn", "app.main:app", "--host", "0.0.0.0", "--port", "443", "--ssl-keyfile", "/code/key.pem", "--ssl-certfile", "/code/cert.pem"]
