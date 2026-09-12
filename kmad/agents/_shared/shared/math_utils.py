# tools/shared/math_utils.py
import numpy as np


def minmax_normalize(arr):
    arr = np.array(arr, dtype=np.float32)
    if len(arr) == 0:
        return arr
    mn, mx = arr.min(), arr.max()
    if mx - mn < 1e-8:
        return np.full_like(arr, 0.5, dtype=np.float32)
    return (arr - mn) / (mx - mn)


def cosine_safe(a, b):
    a = np.array(a, dtype=np.float32)
    b = np.array(b, dtype=np.float32)
    na = np.linalg.norm(a)
    nb = np.linalg.norm(b)
    if na < 1e-8 or nb < 1e-8:
        return 0.0
    return float(np.dot(a, b) / (na * nb + 1e-8))


def jaccard_score(a, b):
    a = set(a)
    b = set(b)
    if len(a) == 0 and len(b) == 0:
        return 0.0
    return len(a & b) / (len(a | b) + 1e-8)