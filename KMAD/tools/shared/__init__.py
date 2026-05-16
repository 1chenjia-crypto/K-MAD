# tools/shared/__init__.py
from .io_utils import save_json, load_json, save_pickle, load_pickle, write_lines, read_lines
from .text_utils import normalize_gene, normalize_text, normalize_concept, clean_gene_name
from .encoder_utils import init_encoder, encoder_ready, encode_texts
from .math_utils import minmax_normalize, cosine_safe, jaccard_score

__all__ = [
    "save_json", "load_json", "save_pickle", "load_pickle", "write_lines", "read_lines",
    "normalize_gene", "normalize_text", "normalize_concept", "clean_gene_name",
    "init_encoder", "encoder_ready", "encode_texts",
    "minmax_normalize", "cosine_safe", "jaccard_score",
]