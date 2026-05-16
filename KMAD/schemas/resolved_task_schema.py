# schemas/resolved_task_schema.py
# -*- coding: utf-8 -*-

from typing import List, Optional
from pydantic import BaseModel


class ResolvedTaskInput(BaseModel):
    task_name: str
    gene_list_path: str
    keywords: List[str]
    mode: str = "full"

    literature_db_file: str
    string_db_file: str
    output_dir: str

    run_kagent: bool = True
    run_magent: bool = True
    run_eagent: bool = True
    enable_macp: bool = True

    kagent_output_dir: Optional[str] = None
    magent_output_dir: Optional[str] = None
    eagent_output_dir: Optional[str] = None
    macp_output_dir: Optional[str] = None