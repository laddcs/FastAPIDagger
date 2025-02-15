import json
import os
import requests
from jsonschema import validate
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
TOPIC = "ss2.data.elset.sgp4"

# Authentication credentials
USERNAME, PASSWORD = get_kafka_credentials()
PUBLIC_IP = "20.97.129.68"

def call_amc_endpoint(line1, line2):
    """Calls the fullAMC endpoint with TLE data and returns the JSON response."""
    url = f"https://{PUBLIC_IP}/fullAMC/"
    try:
        payload = {"line1": line1, "line2": line2, "return_json": True}
        response = requests.post(url, json=payload, verify=False)  # Disable SSL warnings
        if response.status_code == 200:
            return response.json()
        else:
            return {"error": f"Failed AMC run with status code {response.status_code}"}
    except Exception as e:
        return {"error": str(e)}
    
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
        # Deserialize headers
        headers = {k: json.loads(v.decode('utf-8')) for k, v in message.headers}

        # Optional: validate against schema
        #validate(instance=headers, schema=header_schema)
        #validate(instance=message.value, schema=payload_schema)

        print("Message Headers:", headers)
        print("Message Payload:", message.value)

        # Process the message
        # Call the fullAMC endpoint
        if "line1" in message and "line2" in message:
            line1 = message.value["line1"]
            line2 = message.value["line2"]
            amc_response = call_amc_endpoint(line1, line2)
            print(amc_response)

        
if __name__ == "__main__":
    main()
