import json
import time
import os
from datetime import datetime, timezone
import uuid
from jsonschema import validate
from kafka import KafkaProducer
import requests


kafka_properties_file = "../../kafka.properties"

def get_current_time():
    # Get the current time in UTC and format it to ISO 8601 with a 'Z'
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

# Function to load credentials from kafka.properties
def get_kafka_credentials():
    username = None
    password = None
    try:
        # Get the absolute path for clarity
        absolute_path = os.path.abspath(kafka_properties_file)
        with open(absolute_path, "r") as file:
            for line in file:
                # Strip whitespace and check for the key
                line = line.strip()
                if "username=" in line and "password=" in line:
                    # Extract username and password from the line
                    username_start = line.find('username="') + len('username="')
                    username_end = line.find('"', username_start)
                    username = line[username_start:username_end]

                    password_start = line.find('password="') + len('password="')
                    password_end = line.find('"', password_start)
                    password = line[password_start:password_end]
                    break
        return username, password
    except FileNotFoundError:
        print(f"Error: {kafka_properties_file} not found.")
        return None, None
    except Exception as e:
        print(f"Error while reading {kafka_properties_file}: {e}")
        return None, None
    
# Kafka broker information
BROKERS = [
    "b-2-public.apollocluster.isivjt.c3.kafka.us-gov-west-1.amazonaws.com:9196",
    "b-1-public.apollocluster.isivjt.c3.kafka.us-gov-west-1.amazonaws.com:9196"
]
TOPIC = "ss5.service.heartbeat"
PUBLIC_IP = "172.175.47.15"
# Authentication credentials
USERNAME, PASSWORD = get_kafka_credentials()

def call_run_cpp():
    """Call the /runCPP/ endpoint and ensure it executes successfully."""
    url = f"https://{PUBLIC_IP}/runCPP/"

    try:
        response = requests.post(url, timeout=10, verify=False)  # Use POST request
        if response.status_code == 200 or response.status_code == 204:
            print(f"runCPP succeeded on {PUBLIC_IP}")
            return True
        else:
            print(f"runCPP failed: HTTP {response.status_code}")
            return False
    except requests.RequestException as e:
        print(f"runCPP request error: {e}")
        return False

def main():
    while True:
        if call_run_cpp():
            status = "online"
        else:
            status = "not online"
        # Load header schema
        with open(os.path.join(os.path.dirname(__file__), "schemas/header_schema.json")) as f:
            header_schema = json.load(f)

        # Load payload schema
        with open(os.path.join(os.path.dirname(__file__), "schemas/payload_schema.json")) as f:
            payload_schema = json.load(f)
        id = str(uuid.uuid4())
        HEADER = {
            "messageId": id,
            "messageTime": get_current_time(),
            "messageVersion": "0.1.0",
            "subsystem": "ss5",
            "dataProvider": "PointPro",
            "dataType": "ss5.pointpro.heartbeat",
            "dataVersion": "0.1.0"
        }

        PAYLOAD = {
            "idService": "reentry",
            "status": status,
            "time": get_current_time(),
            "uuid": id
        }
        # Optional: validate against schema
        #validate(instance=HEADER, schema=header_schema)
        #validate(instance=PAYLOAD, schema=payload_schema)

        # Add serialized headers to the Kafka message
        headers = [(k, json.dumps(v).encode('utf-8')) for k, v in HEADER.items()]
        # Initialize the Kafka producer with SASL_SSL and SCRAM-SHA-512
        producer = KafkaProducer(
            bootstrap_servers=BROKERS,
            security_protocol="SASL_SSL",  # Use encrypted communication
            sasl_mechanism="SCRAM-SHA-512",  # SCRAM-SHA-512 for authentication
            sasl_plain_username=USERNAME,
            sasl_plain_password=PASSWORD,
            value_serializer=lambda v: json.dumps(v).encode('utf-8'),
        )

        try:
            # Send message with header and payload
            producer.send(TOPIC, value=PAYLOAD, headers=headers)
            print("Heartbeat published")
        finally:
            producer.flush()
        
        time.sleep(60)

if __name__ == "__main__":
    main()
    