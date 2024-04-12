import fastapi
from fastapi import FastAPI, File, UploadFile
from pydantic import BaseModel
import pydantic
import shutil
import subprocess

class daggerInput(BaseModel):
    filename: str
    variable_name: str

app = FastAPI()

@app.get("/")
def root():
    return {"Hello": fastapi.__version__}


@app.post("/uploadfile/") # Can upload a file with this endpoint that is used as input to DAGGER
async def create_upload_file(file: UploadFile = File(...)):
    try:
        with open(file.filename, "wb") as buffer:
            shutil.copyfileobj(file.file, buffer)
    except:
        return {"message": "File failed to upload to the server"}
    finally:
        return {"message": "File successfully uploaded"}

@app.post("/dagger/")  
async def run_dagger(inputs: daggerInput):
    script_path = "aePluswgan.py"
    
    # Running the Python script
    try:
        result = subprocess.run(['python3.8', script_path, inputs.filename, inputs.variable_name], text=True, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        return {"message": "Script executed successfully", "output": result.stdout}
    except subprocess.CalledProcessError as e:
        return {"error": "Script execution failed", "details": e.stderr}
    





