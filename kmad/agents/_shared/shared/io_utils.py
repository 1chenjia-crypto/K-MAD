# tools/shared/io_utils.py
import os
import json
import pickle
import pandas as pd

def save_csv(data, filepath, **kwargs):
    """Save data to CSV. Data can be a DataFrame or a list of dicts/lists."""
    if not isinstance(data, pd.DataFrame):
        data = pd.DataFrame(data)
    data.to_csv(filepath, index=False, **kwargs)


def safe_mkdir(path: str):
    os.makedirs(path, exist_ok=True)


def save_json(obj, path: str):
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=2, ensure_ascii=False)


def load_json(path: str):
    with open(path, "r", encoding="utf-8") as f:
        return json.load(f)


def save_pickle(obj, path: str):
    with open(path, "wb") as f:
        pickle.dump(obj, f)


def load_pickle(path: str):
    with open(path, "rb") as f:
        return pickle.load(f)


def write_lines(path: str, lines):
    with open(path, "w", encoding="utf-8") as f:
        for x in lines:
            f.write(str(x) + "\n")


def read_lines(path: str):
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        return [line.strip() for line in f if line.strip()]