#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Nov  3 14:15:24 2026

@author: viktor
"""

import re
from pathlib import Path
from PIL import Image, ImageOps
import pytesseract
import numpy as np

root = Path("/home/viktor/Dokumente/Doktor/ENS_BRGM/Code/data/asperity_statistics/smooth_distributions/phase_transition_1030/infofiles")   # parent directory of the numbered folders
title_frac = 0.08                     # top fraction of the image containing the title

# "Asperity count = abc, Area ratio = 0.xyz"
# [\dOolI|] tolerates common OCR confusions; fixed below.
pattern = re.compile(
    r"count\s*[=:]\s*([\dOolI|]{1,4})\D+?Area\s*ratio\s*[=:]\s*([0Oo])\s*[.,]\s*([\dOolI|]{1,3})",
    re.IGNORECASE,
)
fix = str.maketrans({"O": "0", "o": "0", "l": "1", "I": "1", "|": "1"})

def folder_key(p):
    m = re.search(r"\d+", p.parent.name)
    return int(m.group()) if m else float("inf")

def preprocess(img, scale, binarize):
    img = ImageOps.autocontrast(img)
    img = img.resize((img.width * scale, img.height * scale), Image.LANCZOS)
    if binarize:
        img = img.point(lambda v: 255 if v > 140 else 0)
    return img

def read_title(png):
    img = Image.open(png).convert("L")
    w, h = img.size
    title = img.crop((0, 0, w, int(h * title_frac)))
    for scale, binarize in [(3, False), (4, False), (3, True), (5, True)]:
        text = pytesseract.image_to_string(
            preprocess(title, scale, binarize), config="--psm 7"
        )
        m = pattern.search(text)
        if m:
            count = int(m.group(1).translate(fix))
            ratio = float("0." + m.group(3).translate(fix))
            if 1 <= count <= 9999:       # sanity check; tighten if you like
                return count, ratio, text
    return None, None, text

target_name = "DCmap.png"
folders, counts, ratios, rows, failed = [], [], [], [], []

for png in sorted(root.glob(f"*/{target_name}"), key=folder_key):
    count, ratio, text = read_title(png)
    folders.append(png.parent.name)
    if count is None:
        failed.append((png, text.strip()))
        counts.append(np.nan)
        ratios.append(np.nan)
        rows.append(f"{png.parent.name}\tNA\tNA")
    else:
        counts.append(count)
        ratios.append(ratio)
        rows.append(f"{png.parent.name}\t{count}\t{ratio:.3f}")

counts = np.array(counts, dtype=float)   # float, because NaN can't live in an int array
ratios = np.array(ratios, dtype=float)

valid = ~np.isnan(counts)                # mask of successful reads
#print(counts[valid], ratios[valid])

np.savetxt(str(root) + "/areaRatios.txt", np.round(ratios, 4), fmt='%1.4f')
np.savetxt(str(root) + "/asperityCounts.txt", counts, fmt='%3d')