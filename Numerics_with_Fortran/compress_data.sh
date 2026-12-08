#!/bin/bash

# Directory containing the numbered subfolders
SRC_DIR="./output"   # change this to your folder path if needed

for dir in "$SRC_DIR"/*/; do
    # Strip trailing slash and get just the folder name
    name=$(basename "$dir")

    # Only process folders that are purely numeric
    if [[ "$name" =~ ^[0-9]+$ ]]; then
        echo "Compressing folder $name -> data_${name}.tar.gz"
        tar -czf "data_${name}.tar.gz" -C "$SRC_DIR" "$name"
    fi
done
