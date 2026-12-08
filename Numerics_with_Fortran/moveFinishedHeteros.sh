#!/usr/bin/env bash
# Run from the directory that contains "heterogeneities" and "output".

INPUT_DIR="heterogeneity"
OUTPUT_DIR="output"
DONE_DIR="heteros_done"

mkdir -p "$DONE_DIR"

for outdir in "$OUTPUT_DIR"/*/; do
    i="$(basename "$outdir")"

    # only consider purely numbered folders
    [[ "$i" =~ ^[0-9]+$ ]] || continue

    src="$INPUT_DIR/$i"
    dst="$DONE_DIR/$i"

    if [[ ! -e "$src" ]]; then
        echo "Skipping $i: $src does not exist (already moved?)"
    elif [[ -e "$dst" ]]; then
        echo "Skipping $i: $dst already exists"
    else
        mv "$src" "$dst" && echo "Moved $src -> $dst"
    fi
done
