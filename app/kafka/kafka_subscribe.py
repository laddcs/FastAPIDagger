import json
import os
import requests
from kafka import KafkaConsumer

kafka_properties_file = "../../kafka.properties"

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

BROKERS = [
    "b-2-public.apollocluster.isivjt.c3.kafka.us-gov-west-1.amazonaws.com:9196",
    "b-1-public.apollocluster.isivjt.c3.kafka.us-gov-west-1.amazonaws.com:9196"
]

#TOPIC = "test-environment.ss5"
TOPIC = "ss5.launch.trajectory"

# Authentication credentials
USERNAME, PASSWORD = get_kafka_credentials()
PUBLIC_IP = "4.152.115.114"

def main():
    # Load header schema
    with open(os.path.join(os.path.dirname(__file__), "schemas/header_schema.json")) as f:
        header_schema = json.load(f)

    # Load payload schema
    with open(os.path.join(os.path.dirname(__file__), "schemas/payload_schema.json")) as f:
        payload_schema = json.load(f)

    # Initialize the Kafka consumer with SASL_SSL and SCRAM-SHA-512
    consumer = KafkaConsumer(
        TOPIC,
        bootstrap_servers=BROKERS,
        security_protocol="SASL_SSL",  # Use SASL_SSL for encrypted communication
        sasl_mechanism="SCRAM-SHA-512",  # Use SCRAM-SHA-512 for authentication
        sasl_plain_username=USERNAME,
        sasl_plain_password=PASSWORD,
        auto_offset_reset='earliest',  # Start reading at the earliest message
        enable_auto_commit=True,
        group_id="consumer_group_1",
        value_deserializer=lambda v: json.loads(v.decode('utf-8')),
    )
    # Consume messages
    for message in consumer:
        headers = {}
        for k, v in message.headers:
            try:
                headers[k] = json.loads(v.decode('utf-8'))  # Try to parse as JSON
            except json.JSONDecodeError:
                headers[k] = v.decode('utf-8')  # If it's not JSON, store as a string

        print("Message Headers:", headers)
        print("Message Payload:", message.value)

        
if __name__ == "__main__":
    main()