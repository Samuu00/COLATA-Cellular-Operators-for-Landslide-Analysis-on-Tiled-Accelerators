#!/usr/bin/env python3
"""Ritaglia un DEM ESRI ASCII e scrive una sorgente a disco sulla stessa griglia (caso di regressione, D17).

Uso: make_reference.py <dem.asc> <cartella_out> <riga0> <col0> <righe> <colonne> <riga_src> <col_src> <raggio> <spessore_m>
Righe e colonne sono indici di cella nel DEM intero (riga 0 = nord); il raggio è in celle.
Scrive dem.asc (i valori restano il testo originale) e source.asc.
"""
import pathlib
import sys


def main(dem, out, *numbers):
    r0, c0, rows, cols, sr, sc, radius = map(int, numbers[:7])
    thickness = float(numbers[7])
    header, window = {}, []
    with open(dem, encoding="ascii") as f:
        for _ in range(6):
            key, value = f.readline().split()
            header[key.lower()] = value
        if set(header) != {"ncols", "nrows", "xllcorner", "yllcorner", "cellsize", "nodata_value"}:
            sys.exit("servono le 6 righe di header, NODATA_value compreso")
        nrows, ncols = int(header["nrows"]), int(header["ncols"])
        if min(r0, c0) < 0 or min(rows, cols) < 1 or r0 + rows > nrows or c0 + cols > ncols:
            sys.exit("ritaglio fuori dal DEM")
        for r, line in enumerate(f):
            if r0 <= r < r0 + rows:
                values = line.split()
                if len(values) != ncols:  # il lettore C++ è indifferente agli a capo, questo no
                    sys.exit(f"riga {r}: {len(values)} valori, attesi {ncols} (serve una riga di griglia per riga di testo)")
                window.append(values[c0:c0 + cols])
    if len(window) != rows:
        sys.exit("DEM troncato")

    cell = float(header["cellsize"])
    head = (f"ncols {cols}\nnrows {rows}\nxllcorner {float(header['xllcorner']) + c0 * cell}\n"
            f"yllcorner {float(header['yllcorner']) + (nrows - r0 - rows) * cell}\ncellsize {cell}\n")
    source = [["0"] * cols for _ in range(rows)]
    for r in range(rows):
        for c in range(cols):
            if (r + r0 - sr) ** 2 + (c + c0 - sc) ** 2 <= radius ** 2:
                source[r][c] = repr(thickness)

    out = pathlib.Path(out)
    out.mkdir(parents=True, exist_ok=True)
    for name, grid, nodata in (("dem.asc", window, f"NODATA_value {header['nodata_value']}\n"), ("source.asc", source, "")):
        (out / name).write_text(head + nodata + "\n".join(" ".join(row) for row in grid) + "\n", encoding="ascii")


if __name__ == "__main__":
    if len(sys.argv) != 11:
        sys.exit(__doc__)
    main(*sys.argv[1:])
