import fastapi
from fastapi import BackgroundTasks
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import JSONResponse, FileResponse
from fastapi import FastAPI, File, UploadFile, HTTPException
from pydantic import BaseModel
import shutil
import subprocess
import os
import logging
import datetime
import numpy as np
import pandas as pd
from sklearn import preprocessing
from app.amc import parallel_solve, results_store
from typing import List

logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger("Logger")

errors = {}

# Function to run the script in the background
def run_script_in_background(script_path, filepath="", variable_name=""):
    global errors
    try:
        command = ['/usr/local/bin/python3.8', script_path]
        if filepath:
            command.append(filepath)
        if variable_name:
            command.append(variable_name)
        
        result = subprocess.run(command, text=True, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        logger.info("Script executed successfully")
        return {"output": result.stdout}
    except subprocess.CalledProcessError as e:
        logger.error("Script execution failed")
        current_timestamp = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        errors["errors"] = f'{current_timestamp}: Running script with file {filepath} and variable {variable_name} failed. {e.stderr}'
        logger.error(e.stderr)
        logger.error(e.stdout)
        return {"error": e.stderr, "stdout": e.stdout}
    
    
class daggerInput(BaseModel):
    filename: str
    variable_name: str

app = FastAPI()

app.add_middleware(
    CORSMiddleware,
    allow_origins=["https://purple-flower-063eab40f.5.azurestaticapps.net"],
    allow_credentials=True,
    allow_methods=["*"], 
    allow_headers=["*"], 
)

@app.get("/")
def root():
    return {"Hello": fastapi.__version__}

@app.get("/listresults/")
def listResults():
    global errors
    logger.info("List results")
    response = {}
    
    if errors:
        response["errors"] = errors["errors"]
        errors = {}

    if not os.path.exists("results"):
        response['message'] = 'No results on server'
        return response
    
    files = os.listdir("results")

    response['files'] = files

    return response

@app.get("/getfile/") 
def getfile(filename):
    directory_path = "results"
    file_path = os.path.join(directory_path, filename)
    return FileResponse(file_path)

@app.get("/getfiledata/") # In future might change this to return mean array
def getfiledata(filename, type):

    directory_path = "results"
    file_path = os.path.join(directory_path, filename)
    try:
        if file_path.endswith(".npy"):
            data = np.load(file_path)
            # Convert numpy array to a Python list for JSON serialization
            #return JSONResponse(content=data.tolist())
        elif file_path.endswith(".csv"):
            df = pd.read_csv(file_path)
            data = df.values  # Convert DataFrame to numpy array if necessary
        else:
            return JSONResponse(status_code=400, content={"message": f"File {filename} not found"})
    except Exception as e:
            raise HTTPException(status_code=404, detail=f"Failed to read data from {filename}: {str(e)}")
    
    formattedData = data.T
    scalar = preprocessing.MinMaxScaler(feature_range=(0,1))
    formatted = scalar.fit(formattedData)
    normalized = formatted.transform(formattedData)
    
    data = normalized.T

    if type == "Expected Value":
        data = np.average(data, axis=0)
    elif type == "Variance":
        data = np.var(data, axis=0)

    return JSONResponse(content=data.tolist())


@app.post("/uploadfile/") # Can upload a file with this endpoint that is used as input to DAGGER
async def create_upload_file(file: UploadFile = File(...)):
    directory_path = "data"
    os.makedirs(directory_path, exist_ok=True)
    # Define the path to save the file
    file_path = os.path.join(directory_path, file.filename)
    try:
        with open(file_path, "wb") as buffer:
            shutil.copyfileobj(file.file, buffer)
    except:
        return JSONResponse(status_code=500, content={"message": f"File failed to upload: {e}"})
    finally:
        return JSONResponse(status_code=200, content={"message": "File uploaded successfully"})

@app.post("/uploadTLE/") # Can upload a file with this endpoint that is used as input to DAGGER
async def create_tle_file(tle1: str, tle2: str):
    directory_path = "app/AMC-Python-Orbital/Python_Translation_orbital"
    os.makedirs(directory_path, exist_ok=True)
    # Define the path to save the file
    file_path = os.path.join(directory_path, "tle_input.txt")
    try:
        with open(file_path, "w") as file:
            file.write(tle1 + "\n")
            file.write(tle2 + "\n")
            
        return {"message": "TLE file created successfully"}
    except Exception as e:
        return JSONResponse(status_code=500, content={"message": f"TLE input file failed to create: {str(e)}"})

@app.post("/dagger/")  
async def run_dagger(inputs: daggerInput, background_tasks: BackgroundTasks):
    script_path = "app/dagger.py"
    filepath = "data/" + inputs.filename
    # Add the script execution to background tasks
    background_tasks.add_task(run_script_in_background, script_path, filepath, inputs.variable_name)
    return {"message": "Script execution started, check back for results"}
    
@app.post("/solve/")
def amc(n: int = 1000):
    try:
        # n - number of initial conditions
        initial_condition = np.linspace(0.5, 50.0, n)
        v = np.random.random(n)

        initial_conditions = np.vstack ((initial_condition, v) )
        initial_conditions = np.transpose(initial_conditions)
        task_id = parallel_solve(initial_conditions)
        return {"task_id": task_id}
    except Exception as e:
            logger.error(f"Error in /solve/: {e}")
            raise HTTPException(status_code=500, detail="Internal Server Error")

@app.post("/runAMC/")
def runamc(background_tasks: BackgroundTasks):
    script_path = "app/AMC-Python-Orbital/Parameter_Definition_orbital.py"
    background_tasks.add_task(run_script_in_background, script_path)
    return {"message": "Script is running in the background"}

@app.get("/check_AMC_progress/")
async def check_progress():
    try:
        with open('amc_progress.log', 'r') as file:
            logs = file.read()
        return {"logs": logs}
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))
    
@app.get("/check_AMC_errors/")
async def check_errors():
    error_log_path = 'amc_error.log'
    if os.path.exists(error_log_path):
        try:
            with open(error_log_path, 'r') as file:
                logs = file.read()
            return {"errors": logs}
        except Exception as e:
            raise HTTPException(status_code=500, detail=str(e))
    else:
        return {"errors": "No errors"}
    
@app.get("/getamcresult/{task_id}")
def get_result(task_id: str):
    if task_id not in results_store:
        raise HTTPException(status_code=404, detail="Task ID not found")
    return {"status": "Success", "result": results_store[task_id]}