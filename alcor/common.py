from hashlib import sha256
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def verify():
    expected = json.loads((ROOT / "inputs.json").read_text())
    for name, checksum in expected.items():
        if digest(DATA / name) != checksum:
            raise ValueError(f"Input checksum mismatch in {name}")


def write_json(path, record):
    path.write_text(json.dumps(record, indent=2, allow_nan=False,
                               default=lambda x: x.tolist()) + "\n")
