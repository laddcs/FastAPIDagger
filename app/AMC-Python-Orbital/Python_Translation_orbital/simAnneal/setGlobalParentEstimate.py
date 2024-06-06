#This file will most likely not be used


import multiprocessing

import numpy as np
import multiprocessing

import multiprocessing

def worker_process(conn, val, idx):
    # Receive data from parent process
    data = conn.recv()
    # Perform some calculation using the data
    result = data + val + idx
    # Send the result back to the parent process
    conn.send(result)

def lab_send(val, indices, idx):
    parent_conn, child_conn = multiprocessing.Pipe()
    processes = []
    for i in indices:
        process = multiprocessing.Process(target=worker_process, args=(child_conn, val, i))
        process.start()
        processes.append(process)
    parent_conn.send(idx)
    results = []
    for process in processes:
        results.append(parent_conn.recv())
    for process in processes:
        process.join()
    return results

def setGlobalParentEstimate(val, idx):
    # Send messages to children of parent thread
    numlabs = multiprocessing.cpu_count()
    if idx != numlabs:
        lab_send(val, np.arange(idx + 1, numlabs), idx)