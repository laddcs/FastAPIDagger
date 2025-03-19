import json
import time
import os
from datetime import datetime, timezone
import uuid
from jsonschema import validate
from kafka import KafkaConsumer, KafkaProducer
import kafka
import requests

# This script will subscribe to messages from a certain topic, run AMC endpoint if they contain TLEs, and then publish the results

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

BROKERS = [
    "b-2-public.apollocluster.isivjt.c3.kafka.us-gov-west-1.amazonaws.com:9196",
    "b-1-public.apollocluster.isivjt.c3.kafka.us-gov-west-1.amazonaws.com:9196"
]

#TOPIC = "test-environment.ss5"
SUBSCRIBE_TOPIC = "ss5.launch.nominal"
PUBLISH_TOPIC = "ss5.reentry.prediction"

# Authentication credentials
USERNAME, PASSWORD = get_kafka_credentials()

FULL_AMC_URL = "https://4.152.115.114/fullAMC/"

# Initialize the Kafka consumer with SASL_SSL and SCRAM-SHA-512
consumer = KafkaConsumer(
    SUBSCRIBE_TOPIC,
    bootstrap_servers=BROKERS,
    security_protocol="SASL_SSL",  # Use SASL_SSL for encrypted communication
    sasl_mechanism="SCRAM-SHA-512",  # Use SCRAM-SHA-512 for authentication
    sasl_plain_username=USERNAME,
    sasl_plain_password=PASSWORD,
    auto_offset_reset='earliest',  # Start reading at the earliest message
    enable_auto_commit=True,
    group_id="consumer_group_1",
    value_deserializer=lambda v: json.loads(v.decode('utf-8'))
)

# Initialize Kafka Producer
producer = KafkaProducer(
    bootstrap_servers=BROKERS,
    security_protocol="SASL_SSL",
    sasl_mechanism="SCRAM-SHA-512",
    sasl_plain_username=USERNAME,
    sasl_plain_password=PASSWORD,
    value_serializer=lambda v: json.dumps(v).encode("utf-8"),
)

def process_message(header, payload):
    try:
        # Extract payload from message
        print(f"Received message: {json.dumps(payload, indent=2)}")

        # Ensure "nominals" key exists and is a list
        if "nominals" not in payload or not isinstance(payload["nominals"], list):
            print("No valid 'nominals' field found in message.")
            return
        
        # Extract first nominal TLE
        nominal = payload["nominals"][0]
        line1 = nominal.get("line1")
        line2 = nominal.get("line2")

        if not line1 or not line2:
            print("Missing line1 or line2 in message. Skipping processing.")
            return

        # Call the fullAMC endpoint
        print("Calling fullAMC endpoint...")
        response = requests.post(
            FULL_AMC_URL,
            data={"line1": line1, "line2": line2},
            timeout=60,
            verify=False
        )

        # Re-entry detected
        if response.status_code == 200: 
            PAYLOAD = response.json()
            PAYLOAD["reentry_detected"] = True
            PAYLOAD["message"] = "Re-entry detected"

        # No re-entry detected
        elif response.status_code == 422:
            PAYLOAD = {
                "reentry_detected": False,
                "message": "No re-entry detected",
                "line1": line1,
                "line2": line2
            }

        # Some error
        else: 
            PAYLOAD = {
                "reentry_detected": False,
                "message": "Error occurred when running re-entry check",
                "line1": line1,
                "line2": line2
            }

        if "messageId" in header:
            PAYLOAD["traceability"] = {"messageId": header.get("messageId", str(uuid.uuid4()))}  # Include messageId from incoming message

        id = str(uuid.uuid4())
        HEADER = {
            "messageId": id,
            "messageTime": get_current_time(),
            "messageVersion": "0.1.0",
            "subsystem": "ss5",
            "dataProvider": "PointPro",
            "dataType": "ss5.reentry.prediction",
            "dataVersion": "0.1.0"
        }
        headers = [(k, v.encode('utf-8')) for k, v in HEADER.items()]
        print(headers)
        print(PAYLOAD)
        # Publish results to Kafka
        try:
            print(f"Publishing results to Kafka topic {PUBLISH_TOPIC}...")
            producer.send(PUBLISH_TOPIC, value=PAYLOAD, headers=headers)
            print("Published successfully.")
        finally:
            producer.flush()


    except Exception as e:
        print(f"Error processing message: {e}")
    
def main():
    # Consume messages
    '''message = {
        "launchSite": "Xichang Satellite Launch Center",
        "latitude": 28.246017,
        "longitude": 102.026556,
        "liftoffAt": "2025-01-07T17:39:05Z",
        "eventId": "5824f82a-9525-4b14-aee5-2df0655d2992",
        "nominals": [
            {
                "idElset": "06dfb1ed-635e-47f0-902a-93c2ff81e597",
                "classificationMarking": "U",
                "epoch": "2025-01-07T17:39:05.000000Z",
                "line1": "1 99999U 00000 25051.70929398 .00000000 00000+0 00000+0 0 06",
                "line2": "2 99999 34.9955 17.9910 0000000 0.0000 124.7120 14.98839769 00",
                "createdAt": "2025-02-19T17:26:51.700531Z",
                "source": "IRT",
                "dataMode": "SIMULATED"
            }
        ]
    }
    '''
    
    print("Main")
    for message in consumer:
        headers = {}
        for k, v in message.headers:
            try:
                headers[k] = json.loads(v.decode('utf-8'))  # Try to parse as JSON
            except json.JSONDecodeError:
                headers[k] = v.decode('utf-8')  # If it's not JSON, store as a string
            
        print(headers)
        print(message.value)
        process_message(headers, message.value)

    
        
if __name__ == "__main__":
    main()
