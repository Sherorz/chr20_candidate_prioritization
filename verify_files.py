"""Verify the source snapshot. Use --restore to recreate the large TSV locally."""
import argparse, csv, hashlib, os, tempfile
from pathlib import Path

root = Path(__file__).resolve().parent
large = Path("03_nonoverlapping_cis/all_adjusted_nonoverlapping_pairs.tsv")


def blocks(file):
    while True:
        data = file.read(1024 * 1024)
        if not data:
            break
        yield data


def parts():
    header = None
    for i in range(1, 5):
        path = root / large.with_suffix(f".part{i:02d}.tsv")
        with path.open("rb") as stream:
            line = stream.readline()
            if header is None:
                header = line
                yield line
            elif header != line:
                raise ValueError(f"Header mismatch in {path}")
            yield from blocks(stream)


def verify(stream, row, dest=None):
    h, size = hashlib.sha256(), 0
    for data in stream:
        h.update(data)
        size += len(data)
        if dest is not None:
            dest.write(data)
    if h.hexdigest() != row["sha256"] or size != int(row["bytes"]):
        raise ValueError("Mismatch: " + row["path"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--restore", action="store_true")
    args = parser.parse_args()
    with (root / "SOURCE_SHA256.tsv").open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if len(rows) != 407 or len({r["path"] for r in rows}) != 407:
        raise ValueError("Incomplete manifest")
    for row in rows:
        p = (root / row["path"]).resolve()
        if root not in p.parents:
            raise ValueError("Path outside the snapshot")
        if p == root / large:
            verify(parts(), row)
            if not p.exists():
                continue
        with p.open("rb") as f:
            verify(blocks(f), row)
    print(f"Verified {len(rows)} original files.")
    if args.restore and not (root / large).exists():
        record = next(r for r in rows if r["path"] == str(large))
        with tempfile.NamedTemporaryFile(dir=(root / large).parent) as tmp:
            verify(parts(), record, tmp)
            tmp.flush()
            os.link(tmp.name, root / large)
        print("Restored", large)


if __name__ == "__main__":
    main()
