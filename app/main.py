import fastapi
import json
import asyncio
from fastapi.security import OAuth2PasswordBearer, OAuth2PasswordRequestForm
from jose import JWTError, jwt
from sqlalchemy.orm import Session
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import JSONResponse, FileResponse, HTMLResponse
from fastapi import FastAPI, File, UploadFile, HTTPException, BackgroundTasks, Depends, status, APIRouter, Form, Security
from fastapi.openapi.docs import get_swagger_ui_html
from passlib.context import CryptContext
from pydantic import BaseModel
import shutil
import subprocess
import os
import logging
from datetime import datetime, timedelta, date, timezone
import numpy as np
import pandas as pd
from sklearn import preprocessing
from typing import List, Optional, AsyncGenerator
from app.task_manager import run_all_scripts, run_script
from app.models import Base, User, SessionLocal, engine, UserRole, AMC_Executions
from dotenv import load_dotenv
from starlette.middleware.base import BaseHTTPMiddleware

# Custom Middleware to adjust route visibility
class AdminRouteMiddleware(BaseHTTPMiddleware):
    async def dispatch(self, request, call_next):
        # Access the user and determine if they are an admin
        db = SessionLocal()
        token = request.headers.get("Authorization")
        
        user = None
        if token and token.startswith("Bearer "):
            token = token[len("Bearer "):]
            try:
                payload = jwt.decode(token, SECRET_KEY, algorithms=[ALGORITHM])
                username: str = payload.get("sub")
                user = db.query(User).filter(User.username == username).first()
            except JWTError:
                pass  # Invalid token
        
        # Only show the route in the schema if the user is an admin
        register_route = app.router.routes[-1]  # Assuming register is the last route added
        register_route.include_in_schema = bool(user and user.is_admin)
        
        db.close()
        response = await call_next(request)
        return response


load_dotenv()
SECRET_KEY = os.getenv("SECRET_KEY")
ALGORITHM = "HS256"
ACCESS_TOKEN_EXPIRE_MINUTES = 30

# Set up logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger("Logger")
errors = {}

admin_router = APIRouter()

valid_reentry_TLE = True

async def app_lifespan(app: FastAPI) -> AsyncGenerator:
    db = SessionLocal()
    admin_user = db.query(User).filter_by(is_admin=True).first()
    if admin_user:
        app.include_router(admin_router, dependencies=[Depends(get_current_admin_user)])
        app.add_api_route(
            path="/register",
            endpoint=register_user,
            methods=["POST"],
            response_model=dict,
            tags=["Admin"],
            include_in_schema=True
        )
    yield
    db.close()

app = FastAPI(lifespan=app_lifespan)

app.add_middleware(AdminRouteMiddleware)

@app.get("/docs", include_in_schema=False)
async def custom_swagger_ui_html():
    return get_swagger_ui_html(
        openapi_url=app.openapi_url,
        title=app.title + " - Swagger UI",
        swagger_favicon_url="https://fastapi.tiangolo.com/img/favicon.png",
        swagger_ui_parameters={"displayRequestDuration": True},
    )

@app.get("/pointpro-docs", include_in_schema=False)
async def custom_docs():
    with open("app/custom_swagger.html", "r") as f:
        html_content = f.read()
    return HTMLResponse(content=html_content, status_code=200)
class daggerInput(BaseModel):
    filename: str
    variable_name: str

class UserCreate(BaseModel):
    username: str
    password: str
    is_admin: Optional[bool] = False  # Optional field for admin status

class Token(BaseModel):
    access_token: str
    token_type: str

class TokenData(BaseModel):
    username: Optional[str] = None

def get_db():
    db = SessionLocal()
    try:
        yield db
    finally:
        db.close()

# Password hashing
pwd_context = CryptContext(schemes=["bcrypt"], deprecated="auto")

# OAuth2PasswordBearer instance
oauth2_scheme = OAuth2PasswordBearer(tokenUrl="token")

# Utility functions
def get_password_hash(password):
    return pwd_context.hash(password)

def verify_password(plain_password, hashed_password):
    return pwd_context.verify(plain_password, hashed_password)

def create_access_token(data: dict, expires_delta: Optional[timedelta] = None):
    to_encode = data.copy()
    if expires_delta:
        expire = datetime.now(timezone.utc) + expires_delta
    else:
        expire = datetime.now(timezone.utc) + timedelta(minutes=15)
    to_encode.update({"exp": expire})
    encoded_jwt = jwt.encode(to_encode, SECRET_KEY, algorithm=ALGORITHM)
    return encoded_jwt

def get_user(db: Session, username: str):
    return db.query(User).filter(User.username == username).first()

def authenticate_user(db: Session, username: str, password: str):
    user = get_user(db, username)
    if not user or not verify_password(password, user.hashed_password):
        return False
    return user

async def get_current_user(token: str = Depends(oauth2_scheme), db: Session = Depends(get_db)):
    credentials_exception = HTTPException(
        status_code=status.HTTP_401_UNAUTHORIZED,
        detail="Could not validate credentials",
        headers={"WWW-Authenticate": "Bearer"},
    )
    try:
        payload = jwt.decode(token, SECRET_KEY, algorithms=[ALGORITHM])
        username: str = payload.get("sub")
        if username is None:
            raise credentials_exception
        token_data = TokenData(username=username)
    except JWTError:
        raise credentials_exception
    user = get_user(db, username=token_data.username)
    if user is None:
        raise credentials_exception
    return user

async def get_current_admin_user(current_user: User = Depends(get_current_user)):
    if not current_user.is_admin:
        raise HTTPException(status_code=status.HTTP_403_FORBIDDEN, detail="Not enough permissions")
    return current_user

@app.post("/token", response_model=Token, include_in_schema=False)
async def login_for_access_token(form_data: OAuth2PasswordRequestForm = Depends(), db: Session = Depends(get_db)):
    user = authenticate_user(db, form_data.username, form_data.password)
    if not user:
        raise HTTPException(
            status_code=status.HTTP_401_UNAUTHORIZED,
            detail="Incorrect username or password",
            headers={"WWW-Authenticate": "Bearer"},
        )
    access_token_expires = timedelta(minutes=ACCESS_TOKEN_EXPIRE_MINUTES)
    access_token = create_access_token(data={"sub": user.username, "is_admin": user.is_admin}, expires_delta=access_token_expires)
    
    return {"access_token": access_token, "token_type": "bearer", "is_admin": user.is_admin}


    #return {"access_token": access_token, "token_type": "bearer"}
    
@admin_router.post("/add_execution/", include_in_schema=False)
def add_execution(db: Session = Depends(get_db), current_user: User = Depends(get_current_user)):
    # Create a new execution entry
    new_execution = AMC_Executions(
        id=current_user.id,  # Use the current user's ID
        execution_date=date.today()  # Use today's date
    )
    
    # Add and commit to the database
    db.add(new_execution)
    db.commit()
    db.refresh(new_execution)
    
    return {"message": "Execution added", "execution_id": new_execution.execution_id, "user_id": new_execution.id}

'''app.add_middleware(
    CORSMiddleware,
    allow_origins=["https://purple-flower-063eab40f.5.azurestaticapps.net"],
    allow_credentials=True,
    allow_methods=["*"], 
    allow_headers=["*"], 
)'''

@app.get("/", include_in_schema=False)
def root():
    return {"Hello": fastapi.__version__}

# Function to run the script in the background
async def run_script_in_background(script_path, tle_file):
    global errors
    #try:
    command = ['/usr/bin/python3.8', script_path, tle_file]
    result = await asyncio.create_subprocess_exec(*command, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    stdout, stderr = await result.communicate()
    if result.returncode == 0:
        logger.info("Script executed successfully")
        return {"output": stdout.decode()}
    else:
        logger.error("Script execution failed")
        current_timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        errors["errors"] = f'{current_timestamp}: Running script with TLE file {tle_file} failed. {stderr.decode()}'
        logger.error(stderr.decode())
        return {"error": stderr.decode(), "stdout": stdout.decode()}
    '''except Exception as e:
        logger.error("Exception while running script")
        current_timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
        errors["errors"] = f'{current_timestamp}: Exception while running script with TLE file {tle_file}. {str(e)}'
        logger.error(str(e))
        return {"error": str(e)}'''
    
@app.get("/listresults/", include_in_schema=False)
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

@app.get("/getfile/", include_in_schema=False) 
def getfile(filename):
    directory_path = "results"
    file_path = os.path.join(directory_path, filename)
    return FileResponse(file_path)

@app.get("/getfiledata/", include_in_schema=False) # In future might change this to return mean array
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

@app.post("/uploadfile/", include_in_schema=False) # Can upload a file with this endpoint that is used as input to DAGGER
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

@app.post("/uploadTLE/", tags=["Re-entry events and Impact Location Prediction"], include_in_schema=False, summary="Specify a TLE to use to run AMC")
#async def create_tle_file(line1: str = Form(...), line2: str = Form(...), current_user: User = Depends(get_current_user)):
async def create_tle_file(line1: str = Form(...), line2: str = Form(...)):
    """
    This endpoint creates a TLE file from two provided lines of TLE.

    ### Parameters:
    - line1: First line of the TLE.
    - line2: Second line of the TLE.

    ### Example:

    ```json
    {
        "line1": "TLE line 1",
        "line2": "TLE line 2"
    }
    ```
    """
    global valid_reentry_TLE
    directory_path = "app/AMC_C++"
    os.makedirs(directory_path, exist_ok=True)
    #user_id = current_user.id
    #print(user_id)
    # Define the path to save the file
    file_path = os.path.join(directory_path, "input_tle.txt")
    
    try:
        with open(file_path, "w") as file:
            file.write(line1 + "\n")
            file.write(line2 + "\n")
        
        # Now run the "re_entry_check" executable
        executable_path = os.path.join("app", "AMC_C++", "build")
        executable = "./re_entry_check"

        # Ensure the executable exists
        if not os.path.exists(os.path.join(executable_path, "AMC_run")):
            return JSONResponse(status_code=500, content={"detail": f"Executable not found: {executable_path}"})

        try:
            # Run the "./re_entry_check" command in the "build" directory
            result = subprocess.run([executable], capture_output=True, text=True, cwd=executable_path)
            
            if result.returncode != 0:
                valid_reentry_TLE = False
                raise HTTPException(status_code=500, detail=f"Execution of Re-entry check failed: {result.stderr}. Upload a valid Re-entry TLE.")
            
            # Return the output of the executable
            if "Re-entry Detected" in result.stdout:
                valid_reentry_TLE = True
                return JSONResponse(status_code=200, content={"message": "Valid Re-entry TLE"})
            else:
                valid_reentry_TLE = False
                return JSONResponse(status_code=500, content={"message": f"No Re-entry detected. Upload a valid Re-entry TLE."})
        
        
        except Exception as e:
            valid_reentry_TLE = False
            raise HTTPException(status_code=500, detail=f"Error executing Re-entry check: {str(e)}. Upload a valid Re-entry TLE.")
        
    except Exception as e:
        valid_reentry_TLE = False
        return JSONResponse(status_code=500, content={"message": f"Error uploading/validating Re-entry TLE: {str(e)}"})
    
    
'''@app.post("/uploadTLEOld/", include_in_schema=False) # Can upload a file with this endpoint that is used as input to DAGGER
async def create_tle_file(tles: List[List[str]]):
    directory_path = "app/AMC-Python-Orbital/Python_Translation_orbital"
    os.makedirs(directory_path, exist_ok=True)
    # Define the path to save the file
    file_path = os.path.join(directory_path, "tle_input.txt")
    try:
        with open(file_path, "w") as file:
            for tle in tles:
                file.write(tle[0] + "\n")
                file.write(tle[1] + "\n")       
        return {"message": "TLE file created successfully"}
    except Exception as e:
        return JSONResponse(status_code=500, content={"message": f"TLE input file failed to create: {str(e)}"})'''
    
@app.post("/dagger/", include_in_schema=False,  tags=["Run DAGGER"])  
async def run_dagger(inputs: daggerInput, background_tasks: BackgroundTasks):
    script_path = "app/dagger.py"
    filepath = "data/" + inputs.filename
    # Add the script execution to background tasks
    background_tasks.add_task(run_script_in_background, script_path, filepath, inputs.variable_name)
    return {"message": "Script execution started, check back for results"}

@app.post("/runAMC/",  tags=["Re-entry events and Impact Location Prediction"], include_in_schema=False, summary="Start running the AMC", description="Use the last uploaded TLE file to kick off an instance of AMC for each individual TLE")
async def runamc(background_tasks: BackgroundTasks, current_user: User = Depends(get_current_user)):
    """
    ## Test
    """
    tle_file_path = "app/AMC_numba_4odeint/Python_Translation_orbital/tle_input.txt"
    script_path = "app/AMC_numba_4odeint/Parameter_Definition_orbital.py"
    
    # Read TLE file and split into pairs of lines
    try:
        with open(tle_file_path, "r") as file:
            lines = file.readlines()
        
        # Ensure we have pairs of lines
        if len(lines) % 2 != 0:
            raise ValueError("TLE file does not contain an even number of lines")
        
        tle_pairs = [(lines[i], lines[i+1]) for i in range(0, len(lines), 2)]
        
        # Generate TLE files
        tle_file = ""
        for tle1, tle2 in tle_pairs:
            timestamp = datetime.now().strftime("%Y%m%d%H%M%S%f")
            tle_file = f"app/AMC_numba_4odeint/Python_Translation_orbital/tle_{timestamp}.txt"
            print(tle_file)
            with open(tle_file, "w") as tle:
                tle.write(tle1)
                tle.write(tle2)
        print(script_path)
        # Run all scripts concurrently in the background
        background_tasks.add_task(run_script_in_background, script_path, tle_file)
        
        return {"message": f"Started {len(tle_pairs)} instances of the script"}
    
    except Exception as e:
        logger.error(f"Error in /runAMC/: {e}")
        raise HTTPException(status_code=500, detail=str(e))
        
@app.post("/runAMCOld/", include_in_schema=False)
async def runamc(background_tasks: BackgroundTasks):
    tle_file_path = "app/AMC-Python-Orbital/Python_Translation_orbital/tle_input.txt"
    script_path = "app/AMC-Python-Orbital/Parameter_Definition_orbital.py"
    
    # Read TLE file and split into pairs of lines
    try:
        with open(tle_file_path, "r") as file:
            lines = file.readlines()
        
        # Ensure we have pairs of lines
        if len(lines) % 2 != 0:
            raise ValueError("TLE file does not contain an even number of lines")
        
        tle_pairs = [(lines[i], lines[i+1]) for i in range(0, len(lines), 2)]
        
        # Run script for each TLE pair
        for tle1, tle2 in tle_pairs:
            timestamp = datetime.now().strftime("%Y%m%d%H%M%S%f")
            tle_file = f"app/AMC-Python-Orbital/Python_Translation_orbital/tle_{timestamp}.txt"
            print(tle_file)
            with open(tle_file, "w") as tle:
                tle.write(tle1)
                tle.write(tle2)
            
            background_tasks.add_task(run_script_in_background, script_path, tle_file)
        
        return {"message": f"Started {len(tle_pairs)} instances of the script"}
    
    except Exception as e:
        logger.error(f"Error in /runAMC/: {e}")
        raise HTTPException(status_code=500, detail=str(e))
    
@app.post("/runCPP/", tags=["Re-entry events and Impact Location Prediction"], include_in_schema=False)
async def runcpp():
    global valid_reentry_TLE
    if not valid_reentry_TLE:
        return JSONResponse(status_code=500, content={"error": "Upload a valid Re-entry TLE"})
    
    executable_path = os.path.join("app", "AMC_C++", "build")
    executable = "./AMC_run"

    # Ensure the executable exists
    if not os.path.exists(os.path.join(executable_path, "AMC_run")):
        return JSONResponse(status_code=500, content={"detail": f"Executable not found: {executable_path}"})

    try:
        result = subprocess.run([executable], capture_output=True, text=True, cwd=executable_path)
        
        if result.returncode != 0:
            raise HTTPException(status_code=500, detail=f"Execution failed: {result.stderr, result.stdout}")
            #raise JSONResponse(status_code=500, content={"error": result.stderr})
        
        # Return the output of the executable
        return {"message": "AMC finished executing"}
    
    except Exception as e:
        return JSONResponse(status_code=500, content={"error": f'Error in run_amc{str(e)}'})

@app.get("/download-image/{image_name}",  tags=["Re-entry events and Impact Location Prediction"], include_in_schema=False)
async def download_image(image_name: str, current_user: User = Depends(get_current_user)):
    image_path = os.path.join("app", "AMC_C++", "build", image_name)
    if not os.path.exists(image_path):
        return JSONResponse(status_code=500, content = {"error":f"No image named {image_name} available"})
    try:
        return FileResponse(image_path)
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))

@app.get("/get_Lat_Lon_confidence_plot/",  tags=["Re-entry events and Impact Location Prediction"], include_in_schema=False)
async def download_image(current_user: User = Depends(get_current_user)):
    image_path = os.path.join("app", "AMC_C++", "build", "Lat_Lon_confidence_plot.png")
    if not os.path.exists(image_path):
        return JSONResponse(status_code=500, content = {"error":"No Lat_Lon_confidence_plot available"})
    try:
        return FileResponse(image_path)
    except Exception as e:
        return JSONResponse(status_code=500, content={"error": str(e)})

@app.post("/fullAMC/", tags=["Re-entry events and Impact Location Prediction"], include_in_schema=True, summary="Run Full AMC Process")
async def full_amc(line1: str = Form(...), line2: str = Form(...), current_user: User = Depends(get_current_user)):
#async def full_amc(line1: str = Form(...), line2: str = Form(...)):
    """
    This endpoint runs the full AMC process and gets the resulting confidence plot

    ### Parameters:
    - line1: First line of the TLE.
    - line2: Second line of the TLE.

    ### Example:

    ```json
    {
        "line1": "TLE line 1",
        "line2": "TLE line 2"
    }
    ```
    """
    # Step 1: Upload TLE data
    upload_response = await create_tle_file(line1, line2)
    if isinstance(upload_response, JSONResponse) and upload_response.status_code != 200:
        return JSONResponse(status_code=upload_response.status_code, content=upload_response.body.decode())

    # Step 2: Run the C++ executable
    cpp_response = await runcpp()
    if isinstance(cpp_response, JSONResponse) and cpp_response.status_code != 200:
        return JSONResponse(status_code=cpp_response.status_code, content=cpp_response.body.decode())

    # Step 3: Retrieve the Lat/Lon confidence plot
    try:
        image_path = os.path.join("app", "AMC_C++", "build", "Lat_Lon_confidence_plot.png")
        if not os.path.exists(image_path):
            return JSONResponse(status_code=500, content={"error": "No Lat_Lon_confidence_plot available"})
        
        return FileResponse(image_path)
    except Exception as e:
        return JSONResponse(status_code=500, content={"error": str(e)})

@app.post("/amcFullOrbit/", tags=["Target Search and Reacquire"], include_in_schema=False, summary="Run Target Search and Reacquire AMC")
async def amc_full_orbit(line1: str = Form(...), line2: str = Form(...), nominal_id: str = Form(...)):
    # Step 1: Upload TLE
    directory_path = "app/AMC_Full_orbit"
    os.makedirs(directory_path, exist_ok=True)
    # Define the path to save the file
    file_path = os.path.join(directory_path, f"input_tle_{nominal_id}.txt")
    print(nominal_id)
    try:
        with open(file_path, "w") as file:
            file.write(line1 + "\n")
            file.write(line2 + "\n")
    except Exception as e:
        return JSONResponse(status_code=500, content={"message": f"Error uploading target search and reacquire TLE: {str(e)}"})

    # Step 2: Write TLE to tle_input.txt
    try:
        input_tle_path = os.path.join(directory_path, "input_tle.txt")
        with open(file_path, "r") as source_file:
            content = source_file.read()
        with open(input_tle_path, "w") as target_file:
            target_file.write(content)
    except Exception as e:
        return JSONResponse(status_code=500, content={"message": f"Error copying TLE data to input_tle.txt: {str(e)}"})
    
    # Step 3: Run C++ executable
    build_path = os.path.join("app", "AMC_Full_orbit", "build")
    executable = "./AMC_full_orbit"

    # Ensure the executable exists
    if not os.path.exists(os.path.join(build_path, "AMC_full_orbit")):
        return JSONResponse(status_code=500, content={"detail": f"Executable not found: {build_path}"})

    try:
        result = subprocess.run([executable], capture_output=True, text=True, cwd=build_path)
        
        if result.returncode != 0:
            raise HTTPException(status_code=500, detail=f"Execution failed: {result.stderr, result.stdout}")
            #raise JSONResponse(status_code=500, content={"error": result.stderr})
    
    except Exception as e:
        return JSONResponse(status_code=500, content={"error": f'Error in amc_full_orbital: {str(e)}'})

    # Step 4: Retrieve JSON
    point_cloud_path = os.path.join(build_path, "Point_Cloud_output.json")
    try:
        with open(point_cloud_path, "r") as json_file:
            point_cloud_data = json.load(json_file)
        return JSONResponse(status_code=200, content=point_cloud_data)
    except FileNotFoundError:
        return JSONResponse(status_code=404, content={"message": "Point_Cloud_output.json not found"})
    except Exception as e:
        return JSONResponse(status_code=500, content={"message": f"Error reading Point_Cloud_output.json: {str(e)}"})

@admin_router.post("/register", tags = ["Account"], response_model=dict, include_in_schema=True)
def register_user(
    user: UserCreate, 
    db: Session = Depends(get_db), 
    current_user: User = Security(get_current_admin_user)
):
    # Register a new user, only accessible by admin users
    db_user = get_user(db, user.username)
    if db_user:
        raise HTTPException(
            status_code=status.HTTP_400_BAD_REQUEST,
            detail="Username already registered",
        )
    
    hashed_password = get_password_hash(user.password)
    new_user = User(username=user.username, hashed_password=hashed_password, is_admin=user.is_admin)
    db.add(new_user)
    db.commit()
    db.refresh(new_user)
    return {"username": new_user.username, "is_admin": new_user.is_admin}

@app.post("/changePassword", tags=["Account"], include_in_schema=True, summary="Change Password")
async def change_password(current_password: str = Form(...), new_password: str = Form(...), current_user: User = Depends(get_current_user), db: Session = Depends(get_db)):
    """
    Allows authenticated users to change their password.

    ### Parameters:
    - current_password: The user's current password.
    - new_password: The new password they want to set.

    """
    # Ensure user is authenticated
    if not current_user:
        raise HTTPException(
            status_code=status.HTTP_401_UNAUTHORIZED,
            detail="Unauthorized - Please sign in to change your password",
            headers={"WWW-Authenticate": "Bearer"},
        )
    
    user = current_user
    
    # Verify current password
    if not verify_password(current_password, user.hashed_password):
        raise HTTPException(
            status_code=status.HTTP_400_BAD_REQUEST,
            detail="Current password is incorrect"
        )
    
    # Update to new password
    hashed_new_password = get_password_hash(new_password)
    user.hashed_password = hashed_new_password
    db.commit()
    db.refresh(user)
    
    return {"message": "Password updated successfully"}

@app.get("/check_AMC_progress/", include_in_schema=False)
async def check_progress():
    try:
        with open('amc_progress.log', 'r') as file:
            logs = file.read()
        return {"logs": logs}
    except Exception as e:
        raise HTTPException(status_code=500, detail=str(e))
    
@app.get("/check_AMC_errors/", include_in_schema=False)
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
