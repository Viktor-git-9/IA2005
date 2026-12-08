#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Oct 30 12:01:46 2026

@author: viktor
"""

from case_generator import generate_cases

# # 180 maps v = 1.5 original version
# records = generate_cases(
#     config={
#         "mode": "vary_count",
#         "cover_bin_edges": [0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8],
#         "maps_per_bin": 5,
#         "enumerationOrder": "map_fastest",
#         "n_max": 800, # maximum number of total asperities per map
#         "N_max": 50,  # maximum saved trigger asperities per map
#         "max_attempts": 2000,
#         # Replace these with the six initial stresses for your experiment.
#         "tauIniList": [3.33e6, 3.57e6, 3.85e6, 4.17e6, 4.54e6, 4.95e6],
#         "tauYield": 5.0e6,
#         "tauResi": 0.0
#     },
#     save_path="/home/viktor/Dokumente/Doktor/ENS_BRGM/Code/IA2005/Plotting_with_Python/savedDcMaps/vval_1point5",
# )

# 330 maps (v = 1)
records = generate_cases(
    config={
        "mode": "vary_count",
        "cover_bin_edges": [0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8],
        "maps_per_bin": 5,
        "enumerationOrder": "map_fastest",
        "n_max": 800, # maximum number of total asperities per map
        "N_max": 50,  # maximum saved trigger asperities per map
        "max_attempts": 2000,
        # Replace these with the six initial stresses for your experiment.
        "tauIniList": [2.5e6, 2.631578947e6, 2.77778e6, 2.941176471e6, 3.125e6, 3.33e6, 3.57e6, 3.85e6, 4.17e6, 4.54e6, 4.95e6],
        "tauYield": 5.0e6,
        "tauResi": 0.0, 
        # added later (25.11.) for better setup of v = 1.5 experiment
        "b": 1.5,
        "randomSeed": 99
    },
    save_path="/home/viktor/Dokumente/Doktor/ENS_BRGM/Code/IA2005/Plotting_with_Python/savedDcMaps/vval_1point5",
)

# # 330 maps (phase transition 2)
# records = generate_cases(
#     config={
#         "mode": "vary_count",
#         "cover_bin_edges": [0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8],
#         "maps_per_bin": 5,
#         "enumerationOrder": "map_fastest",
#         "n_max": 800, # maximum number of total asperities per map
#         "N_max": 50,  # maximum saved trigger asperities per map
#         "max_attempts": 2000,
#         # Replace these with the six initial stresses for your experiment.
#         "tauIniList": [2.5e6, 2.631578947e6, 2.77778e6, 2.941176471e6, 3.125e6, 3.33e6, 3.57e6, 3.85e6, 4.17e6, 4.54e6, 4.95e6],
#         "tauYield": 5.0e6,
#         "tauResi": 0.0,
#         "b": 2,
#         "randomSeed": 99
#     },
#     save_path="/home/viktor/Dokumente/Doktor/ENS_BRGM/Code/IA2005/Plotting_with_Python/savedDcMaps/330_Cases",
# )

# 660 maps (phase transition v = 1)
# records = generate_cases(
#     config={
#         "mode": "vary_count",
#         "cover_bin_edges": [0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8],
#         "maps_per_bin": [15, 15, 10, 10, 5, 5],
#         "enumerationOrder": "map_fastest",
#         "n_max": 800, # maximum number of total asperities per map
#         "N_max": 50,  # maximum saved trigger asperities per map
#         "max_attempts": 2000,
#         # Replace these with the six initial stresses for your experiment.
#         "tauIniList": [2.5e6, 2.631578947e6, 2.77778e6, 2.941176471e6, 3.125e6, 3.33e6, 3.57e6, 3.85e6, 4.17e6, 4.54e6, 4.95e6],
#         "tauYield": 5.0e6,
#         "tauResi": 0.0,
#         "b": 1,
#         "randomSeed": 99
#     },
#     save_path="/home/viktor/Dokumente/Doktor/ENS_BRGM/Code/IA2005/Plotting_with_Python/savedDcMaps/bVal1",
# )

print(f"Generated {len(records)} cases")
assert len(records) == 330