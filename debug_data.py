import pandas as pd
import networkx as nx

# Define paths
normal_path = "data/processed/weighted/network_normal.txt"

print(f"--- INSPECTING: {normal_path} ---")

# 1. Print the first 5 raw lines of the file
print("\n[RAW FILE CONTENT]")
with open(normal_path, 'r') as f:
    for i in range(5):
        print(repr(f.readline())) # repr() shows hidden spaces/tabs like \t

# 2. Try loading with Pandas
print("\n[PANDAS LOAD TEST]")
try:
    df = pd.read_csv(normal_path, sep='\t', header=0)
    print("Columns found:", df.columns.tolist())
    print("First 5 rows:")
    print(df.head())
    
    # Check what the genes actually look like
    sample_gene = df.iloc[0, 0] # First row, first column
    print(f"\nSample Gene Type: {type(sample_gene)}")
    print(f"Sample Gene Value: '{sample_gene}'")
    
    # 3. Check for your specific genes
    print("\n[SEARCH TEST]")
    target = "PARK2"
    
    # Check Source column
    if target in df.iloc[:, 0].values:
        print(f"✅ FOUND '{target}' in Source column!")
    else:
        print(f"❌ '{target}' NOT found in Source column.")
        # Print close matches?
        matches = [x for x in df.iloc[:, 0].astype(str) if target in x]
        if matches:
            print(f"   Did you mean: {matches[:5]}?")

except Exception as e:
    print(f"CRASH: {e}")