import requests
import pandas as pd
from io import StringIO

import requests
import json

import requests
import json

import requests
import json

import requests
import json

import requests
import json

import requests

import requests

def download_all_ndh2_sequences(ec_number="1.6.5.9"):
    # The 'stream' endpoint avoids the need for manual pagination
    url = "https://rest.uniprot.org/uniprotkb/stream"
    
    params = {
        "query": f"ec:{ec_number} AND taxonomy_id:2",
        "format": "fasta",
        "compressed": "false"
    }
    
    print(f"Streaming all sequences for EC {ec_number}...")
    response = requests.get(url, params=params)
    
    if response.status_code == 200:
        with open("ndh2_full_stream.fasta", "w") as f:
            f.write(response.text)
        # Check the X-Total-Results header to see how many were actually retrieved
        count = response.headers.get("X-Total-Results", "unknown")
        print(f"Successfully streamed {count} sequences.")
    else:
        print(f"Error {response.status_code}: {response.text}")

#download_all_ndh2_sequences()

from Bio import SeqIO

def apply_length_filter(input_fasta, output_fasta, min_len=300, max_len=450):
    filtered_records = []
    for record in SeqIO.parse(input_fasta, "fasta"):
        if min_len <= len(record.seq) <= max_len:
            filtered_records.append(record)
    
    SeqIO.write(filtered_records, output_fasta, "fasta")
    print(f"Kept {len(filtered_records)} sequences within length bounds.")
apply_length_filter("ndh2_full_stream.fasta", "ndh2_filtered.fasta")