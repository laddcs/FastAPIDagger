# Use an official Python runtime as a parent image
FROM python:3.8.2

# Set the working directory in the container
WORKDIR /code

# Install necessary system dependencies including Boost
RUN apt-get update && apt-get install -y \
    gfortran \
    libopenblas-dev \
    libfftw3-dev \
    curl \
    gnupg2 \
    apt-transport-https \
    unixodbc-dev \
    libboost-all-dev

# Add Microsoft repository and install msodbcsql18 driver
RUN curl https://packages.microsoft.com/keys/microsoft.asc | apt-key add - && \
    curl https://packages.microsoft.com/config/debian/10/prod.list > /etc/apt/sources.list.d/mssql-release.list && \
    apt-get update && \
    ACCEPT_EULA=Y apt-get install -y msodbcsql18 && \
    apt-get clean

# Upgrade pip and install Jupyter
RUN pip install --no-cache-dir --upgrade pip
RUN pip install --no-cache-dir jupyter

# Copy the requirements file
COPY ./requirements.txt /code/requirements.txt

# Install Python dependencies
RUN pip install --no-cache-dir --upgrade --default-timeout=1000000 -r requirements.txt

# Copy the application code and other necessary files into the container
COPY ./app /code/app
COPY ./results /code/results
COPY ./cert.pem /code/cert.pem
COPY ./key.pem /code/key.pem

# Set the working directory to the build folder of the C++ project
WORKDIR /code/app/AMC_C++_2024-09-09/build

# Run CMake to configure the project, then build it with Make
RUN cmake .. && make -j8
# Expose the port the app runs on
EXPOSE 443

# Start the FastAPI application with SSL
CMD ["uvicorn", "app.main:app", "--host", "0.0.0.0", "--port", "443", "--ssl-keyfile", "/code/key.pem", "--ssl-certfile", "/code/cert.pem"]
