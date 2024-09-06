import subprocess
import concurrent.futures
from typing import List

def run_script(script_path, tle_file):
    try:
        command = ['/usr/local/bin/python3.8', script_path, tle_file]
        result = subprocess.run(command, text=True, capture_output=True)
        if result.returncode == 0:
            return {"output": result.stdout}
        else:
            return {"error": result.stderr, "stdout": result.stdout}
    except Exception as e:
        return {"error": str(e)}

def run_all_scripts(script_path, tle_files: List[str]):
    with concurrent.futures.ProcessPoolExecutor() as executor:
        futures = [executor.submit(run_script, script_path, tle_file) for tle_file in tle_files]
        results = [future.result() for future in concurrent.futures.as_completed(futures)]
    return results
