#!/usr/bin/env python

import pandas as pd
import sys
from math import log2

input_file = sys.argv[1]
logfc_column = sys.argv[2]
fc_threshold = sys.argv[3]
fc_cardinality = sys.argv[4]
stat_column = sys.argv[5]
stat_threshold = sys.argv[6]
stat_cardinality = sys.argv[7]
prefix = sys.argv[8]

if not input_file.lower().endswith(('.csv', '.tsv', '.txt')):
    sys.exit("Please provide a .csv, .tsv or .txt file!")

# Determine the separator based on file extension
sep = ',' if input_file.lower().endswith('.csv') else '\t'

# Read the input file
table = pd.read_csv(input_file, sep=sep)

# Calculate log2 fold change threshold
logfc_threshold = log2(float(fc_threshold))

# define evaluation
def evaluate_condition(x, threshold, cardinality):
    if cardinality == ">=":
        return x >= threshold
    elif cardinality == "<=":
        return x <= threshold
    elif cardinality == ">":
        return x > threshold
    elif cardinality == "<":
        return x < threshold
    else:
        raise ValueError(f"Invalid cardinality: {cardinality}")

# Apply filters
mask = (
    table[logfc_column].notna() &
    table[stat_column].notna() &
    table[logfc_column].abs().apply(lambda x: evaluate_condition(x, logfc_threshold, fc_cardinality)) &
    table[stat_column].apply(lambda x: evaluate_condition(x, float(stat_threshold), stat_cardinality))
)
filtered_table = table[mask]
filtered_table_up = filtered_table[filtered_table[logfc_column] > 0]
filtered_table_down = filtered_table[filtered_table[logfc_column] < 0]

# Write the filtered table
filtered_table.to_csv(f"{prefix}_filtered.tsv", sep='\t', index=False)
filtered_table_up.to_csv(f"{prefix}_filtered_up.tsv", sep='\t', index=False)
filtered_table_down.to_csv(f"{prefix}_filtered_down.tsv", sep='\t', index=False)
