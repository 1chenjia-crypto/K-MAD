# tools/shared/encoder_utils.py
import numpy as np
import torch
from transformers import AutoTokenizer, AutoModel

_TOKENIZER = None
_MODEL = None
_DEVICE = None


def init_encoder(model_path: str):
    global _TOKENIZER, _MODEL, _DEVICE
    if _MODEL is not None:
        return

    _TOKENIZER = AutoTokenizer.from_pretrained(model_path)
    _MODEL = AutoModel.from_pretrained(model_path)
    _MODEL.eval()

    _DEVICE = torch.device("cuda:0" if torch.cuda.is_available() else "cpu")
    _MODEL.to(_DEVICE)


def encoder_ready():
    return _MODEL is not None and _TOKENIZER is not None


def encode_texts(texts, batch_size=16, max_length=256):
    global _TOKENIZER, _MODEL, _DEVICE
    if not encoder_ready():
        raise RuntimeError("Encoder not initialized. Call init_encoder() first.")

    if len(texts) == 0:
        return np.zeros((0, 768), dtype=np.float32)

    out_vecs = []
    for i in range(0, len(texts), batch_size):
        batch = texts[i:i + batch_size]
        inputs = _TOKENIZER(
            batch,
            return_tensors="pt",
            truncation=True,
            max_length=max_length,
            padding=True
        )
        inputs = {k: v.to(_DEVICE) for k, v in inputs.items()}

        with torch.no_grad():
            outputs = _MODEL(**inputs)

        cls_vec = outputs.last_hidden_state[:, 0, :].detach().cpu().numpy()
        out_vecs.append(cls_vec)

    return np.vstack(out_vecs)