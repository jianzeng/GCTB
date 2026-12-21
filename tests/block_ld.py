"""Compare repeated parallel block builds with serial LD on synthetic genotypes."""
import argparse
import math
from pathlib import Path
import random
import struct
import subprocess
import tempfile


def panel(folder):
    rng = random.Random(1805)
    n = 128
    sizes = [23, 7, 39, 11, 5, 17, 31, 13] * 8
    with (folder / "panel.fam").open("w") as fam:
        for i in range(n):
            print(i+1, i+1, 0, 0, 1, -9, file=fam)
    with (folder / "blocks").open("w") as blocks, (folder / "panel.bim").open("w") as bim, \
            (folder / "panel.bed").open("wb") as bed:
        bed.write(bytes([108, 27, 1]))
        print("Block Chrom Start End", file=blocks)
        pos = 1
        for block, size in enumerate(sizes, 1):
            print(block, 1, pos, pos+size-1, file=blocks)
            for _ in range(size):
                print(1, "rs"+str(pos), 0, pos, "A", "G", file=bim)
                genotypes = rng.choices([0, 2, 3], k=n)
                for j in range(0, n, 4):
                    bed.write(bytes([sum(genotypes[j+k] << (2*k) for k in range(4))]))
                pos += 1
    return sizes


def build(binary, folder, name, threads, sizes):
    cmd = [str(binary), "--bfile", "panel", "--make-block-ldm", "--block-info",
           "blocks", "--thread", str(threads), "--out", name]
    result = subprocess.run(cmd, cwd=folder, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            text=True, errors="replace", timeout=120)
    if result.returncode:
        raise RuntimeError(f"{name} failed ({result.returncode}) {result.stdout[-400:]}")
    path = folder / name
    files = {p.name: p.read_bytes() for p in path.iterdir() if p.is_file()}
    assert len(files["snp.info"].splitlines()) == 1 + sum(sizes)
    assert len(files["ldm.info"].splitlines()) == 1 + len(sizes)
    for j, size in enumerate(sizes, 1):
        values = struct.unpack(f"={size*(size+1)//2}f", files[f"block{j}.ldm.bin"])
        assert all(math.isfinite(v) and abs(v) <= 1.001 for v in values)
        assert all(abs(values[k*(k+1)//2-1]-1) < .01 for k in range(1, size+1))
    return files


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("binary", type=Path)
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--repeats", type=int, default=5)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        sizes = panel(folder)
        reference = build((args.reference or args.binary).resolve(), folder, "serial", 1, sizes)
        for i in range(args.repeats):
            current = build(args.binary.resolve(), folder, f"parallel{i}", 4, sizes)
            assert current.keys() == reference.keys()
            for key, expected in reference.items():
                assert current[key] == expected, key
        print(f"{args.repeats} parallel builds matched all {len(reference)} serial files")


if __name__ == "__main__":
    main()
