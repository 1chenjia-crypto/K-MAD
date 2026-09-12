# Installation

Python ≥ 3.9 (developed and tested on 3.11.5). Linux or macOS.

```bash
git clone https://github.com/1chenjia-crypto/K-MAD.git
cd K-MAD
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

If you only need E-Agent without automatic naming, torch and transformers are
optional — install the first three lines of `requirements.txt` and pass
`--no-themes`.

## Check the install

No third-party download is needed for this:

```bash
python tests/test_e_agent.py        # 30 checks
python -m kmad.e_agent.run \
    --modules examples/smoke/modules.csv \
    --edges examples/smoke/edges.csv \
    --resource-dir examples/smoke/resources \
    --no-themes --out /tmp/kmad-smoke
```

Expect `qualifies : True`, `action : ACCEPT`, and four files in `/tmp/kmad-smoke`.

## Third-party resources

Needed for real data, not for the smoke example. See `docs/RESOURCES.md`.

```bash
python scripts/download_resources.py --enrichment --dest resources
python scripts/download_resources.py --verify-only --dest resources
```

## Notes from our own environment

- `transformers` 5.x cannot build a fast tokenizer from a checkpoint that ships
  only `vocab.txt`; the code asks for the slow `BertTokenizer` explicitly. If you
  see "You need to have sentencepiece or tiktoken installed", you are not on this
  code path.
- The module-detection stage pins `python-igraph` 0.11.6 and `leidenalg` 0.10.2,
  which produced the frozen partitions. Other versions may cluster differently.
- Theme generation runs on CPU in seconds for partitions of this size; no GPU is
  required anywhere.
