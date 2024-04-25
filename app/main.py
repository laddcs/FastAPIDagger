import fastapi
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import JSONResponse
from fastapi import FastAPI, File, UploadFile
from pydantic import BaseModel
import shutil
import subprocess
import os
import logging

logging.basicConfig(level=logging.DEBUG)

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
    files = os.listdir("results")
    
    # Return the list of filenames
    return files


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

@app.post("/dagger/")  
async def run_dagger(inputs: daggerInput):
    script_path = "app/dagger.py"
    filepath = "data/" + inputs.filename
    # Running the Python script
    try:
        result = subprocess.run(['/usr/local/bin/python3.8', script_path, filepath, inputs.variable_name], text=True, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        return {"message": "Script executed successfully", "output": result.stdout}
    except subprocess.CalledProcessError as e:
        return {"error": "Script execution failed", "details": e.stderr, "stdout": e.stdout}
    





