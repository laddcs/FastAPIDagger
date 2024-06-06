FROM python:3.8.2

WORKDIR /code

RUN apt-get update && apt-get install -y \
    gfortran \
    libopenblas-dev \
    libfftw3-dev

RUN pip install --no-cache-dir --upgrade pip
RUN pip install --no-cache-dir jupyter

COPY ./requirements.txt /code/requirements.txt

# Install dependencies with no cache to reduce layer size
RUN pip install --no-cache-dir --upgrade --default-timeout=1000000 -r requirements.txt
# Copy the code into the working directory
COPY ./app /code/app
COPY ./results /code/results

# Copy SSL certificate and key into the container
COPY ./cert.pem /code/cert.pem
COPY ./key.pem /code/key.pem

# Expose the port the app runs on
EXPOSE 443

# Tell uvicorn to start spin up our code, which will be running inside the container now
CMD ["uvicorn", "app.main:app", "--host", "0.0.0.0", "--port", "443", "--ssl-keyfile", "/code/key.pem", "--ssl-certfile", "/code/cert.pem"]