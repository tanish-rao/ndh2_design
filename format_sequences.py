import requests
import time
from Bio import SeqIO

def run_updated_id_mapping(accession_list):
    url = "https://rest.uniprot.org/idmapping/run"
    data = {
        "from": "UniProtKB_AC-ID",
        "to": "UniProtKB", 
        "ids": ",".join(accession_list)
    }
    response = requests.post(url, data=data)
    if response.status_code == 200:
        job_id = response.json().get('jobId')
        print(f"Job started! Job ID: {job_id}")
        return job_id
    else:
        print(f"Error {response.status_code}: {response.text}")
        return None

def check_status_and_download(job_id):
    status_url = f"https://rest.uniprot.org/idmapping/status/{job_id}"
    
    while True:
        r = requests.get(status_url, allow_redirects=False)
        if r.status_code == 303:
            status = 'FINISHED'
        else:
            status = r.json().get('jobStatus')
        
        print(f"Current Status: {status}")
        
        if status == 'FINISHED':
            # We use the JSON stream endpoint—it's the most robust
            results_url = f"https://rest.uniprot.org/idmapping/uniprotkb/results/stream/{job_id}?format=json"
            
            print("Starting DNA metadata stream...")
            response = requests.get(results_url)

            if response.status_code == 200:
                with open("ndh2_data.json", "w") as f:
                    f.write(response.text)
                print("Success! Data saved to ndh2_data.json")
                return True
            else:
                print(f"Download Error {response.status_code}: {response.text}")
                return False
        
        elif status == 'FAILED':
            print("Mapping job failed.")
            return False
        
        time.sleep(10)

import json

def extract_dna_mapping(json_file):
    with open(json_file, 'r') as f:
        data = json.load(f)
    
    mapping = {}
    for result in data.get('results', []):
        u_id = result['from']
        to_data = result.get('to', {})
        
        # Look specifically for the EMBL cross-reference
        xrefs = to_data.get('uniProtKBCrossReferences', [])
        for ref in xrefs:
            if ref['database'] == 'EMBL':
                # We need the ProteinId (e.g., ABD30003.1) to fetch the CDS
                dna_id = next((p['value'] for p in ref['properties'] if p['key'] == 'ProteinId'), None)
                if dna_id:
                    mapping[u_id] = dna_id
                    break
    
    print(f"Extracted {len(mapping)} DNA cross-references.")
    return mapping



def fetch_dna_in_batches(mapping, output_file="ndh2_dna_all.fasta", batch_size=200):
    all_ids = list(mapping.values())
    total_ids = len(all_ids)
    print(f"Starting batch retrieval for {total_ids} sequences...")
    
    start_time = time.time()
    
    with open(output_file, "w") as f:
        for i in range(0, total_ids, batch_size):
            batch = all_ids[i : i + batch_size]
            batch_str = ",".join(batch)
            
            # Tracking stats
            current_batch_num = (i // batch_size) + 1
            total_batches = (total_ids + batch_size - 1) // batch_size
            
            print(f"Processing batch {current_batch_num}/{total_batches}...", end=" ")
            
            url = f"https://www.ebi.ac.uk/ena/browser/api/fasta/{batch_str}?download=true"
            
            try:
                response = requests.get(url)
                if response.status_code == 200 and response.text.startswith(">"):
                    f.write(response.text)
                    
                    # Time calculation logic
                    elapsed = time.time() - start_time
                    avg_time_per_batch = elapsed / current_batch_num
                    remaining_batches = total_batches - current_batch_num
                    estimated_remaining = (remaining_batches * avg_time_per_batch) / 60
                    
                    print(f"Done. (Est. {estimated_remaining:.1f} mins remaining)")
                else:
                    print(f"FAILED. Status: {response.status_code}")
                
                # Small sleep to respect EBI rate limits
                time.sleep(1) 
                
            except Exception as e:
                print(f"Error: {e}")
                
    total_time = (time.time() - start_time) / 60
    print(f"\nCompleted! Total time: {total_time:.1f} minutes.")

# Execution
'''ids = [rec.id.split('|')[1] for rec in SeqIO.parse("ndh2_filtered.fasta", "fasta")]
# Testing with a small subset as you intended
job_id = run_updated_id_mapping(ids)
if job_id:
    check_status_and_download(job_id)

dna_map = extract_dna_mapping("ndh2_data.json")

fetch_dna_in_batches(dna_map)'''

def create_genslm_corpus(input_fasta, output_txt):
    count = 0
    with open(output_txt, "w") as out:
        for record in SeqIO.parse(input_fasta, "fasta"):
            dna = str(record.seq).upper()
            # Ensure we only take full codons (multiples of 3)
            # This is critical to keep the model "in frame"
            codons = [dna[i:i+3] for i in range(0, len(dna), 3) if len(dna[i:i+3]) == 3]
            
            if len(codons) > 0:
                out.write(" ".join(codons) + "\n")
                count += 1
    print(f"Created corpus with {count} sequences for GenSLM training.")

create_genslm_corpus("ndh2_dna_all.fasta", "ndh2_train.txt")

