"""Readers for the original particle format and VASP POSCAR coordinates."""

from pathlib import Path

import numpy as np

from .geometry import Box


def read_posfile(path):
    """Read the original box, symbols, positions, velocities, charges and flags."""
    lines = [
        line.split() for line in Path(path).read_text().splitlines() if line.strip()
    ]
    origin, upper = np.asarray(lines[:2], dtype=float)
    if any(len(row) != 11 for row in lines[2:]) or len(lines) < 3:
        raise ValueError("Each particle requires a symbol and ten numeric fields")
    symbols = [row[0] for row in lines[2:]]
    numeric = np.asarray([row[1:] for row in lines[2:]], dtype=float)
    return (
        Box(upper - origin, origin),
        symbols,
        numeric[:, :3],
        numeric[:, 3:6],
        numeric[:, 6],
        numeric[:, 7:10].astype(bool),
    )


def read_poscar(path):
    """Read a VASP 5 POSCAR, including scale and selective dynamics flags."""
    lines = Path(path).read_text().splitlines()
    scale = float(lines[1].split()[0])
    cell = np.asarray([row.split()[:3] for row in lines[2:5]], dtype=float)
    if scale < 0:
        scale = (-scale / abs(np.linalg.det(cell))) ** (1 / 3)
    if scale <= 0:
        raise ValueError("Invalid POSCAR scale")
    cell *= scale
    elements, counts = lines[5].split(), list(map(int, lines[6].split()))
    if len(elements) != len(counts) or any(count < 0 for count in counts):
        raise ValueError("Invalid species counts")
    symbols = [symbol for symbol, count in zip(elements, counts) for _ in range(count)]
    selective = lines[7].strip().lower().startswith("s")
    index = 8 if selective else 7
    rows = [line.split() for line in lines[index + 1 : index + 1 + len(symbols)]]
    if len(rows) != len(symbols):
        raise ValueError("Missing POSCAR coordinates")
    positions = np.asarray([row[:3] for row in rows], dtype=float)
    mode = lines[index].strip().lower()
    if mode.startswith("d"):
        positions = positions @ cell
    elif mode.startswith(("c", "k")):
        positions *= scale
    else:
        raise ValueError("Unknown coordinate mode")
    flags = (
        np.asarray([[flag.upper() == "T" for flag in row[3:6]] for row in rows])
        if selective
        else np.ones_like(positions, dtype=bool)
    )
    if flags.shape != positions.shape:
        raise ValueError("Missing selective dynamics flags")
    return cell, symbols, positions, flags
