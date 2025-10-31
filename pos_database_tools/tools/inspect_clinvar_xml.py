"""
ClinVar XML Inspector
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

This tool extracts variant information from the PMID 32885271 dataset and fetches detailed
ClinVar XML data for inspection and debugging purposes.
"""

import argparse
import time
import xml.etree.ElementTree as ET
from pathlib import Path
from xml.dom import minidom

import pandas as pd
import requests
import yaml


def pretty_print_xml(xml_string):
    """Pretty print XML string with proper indentation."""
    try:
        dom = minidom.parseString(xml_string)
        return dom.toprettyxml(indent="  ")
    except:
        return xml_string


def search_clinvar_for_variant(gene, cdna, protein, api_key=None):
    """Search for the ClinVar ID that corresponds to the variant data"""
    esearch_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"

    # Build the search term with proper field tags
    terms = []
    if gene:
        terms.append(f"{gene}[gene]")
    if cdna:
        terms.append(f"{cdna}[cdna]")
    if protein:
        terms.append(f"{protein}[protein]")

    if not terms:
        print("WARNING: No search terms provided.")
        return []
   
    search_term = " AND ".join(terms)

    params = {
        "db": "clinvar",
        "term": search_term,
        "retmax": 5,
        "retmode": "json",
    }
    if api_key:
        params["api_key"] = api_key

    try:
        time.sleep(0.5)
        response = requests.get(esearch_url, params=params, timeout=15)
        response.raise_for_status()
        data = response.json()
        ids = data.get("esearchresult", {}).get("idlist", [])
        return ids

    except Exception as e:
        print(f"ClinVar search failed: {e}")
        return []


def fetch_and_show_clinvar_xml(clinvar_id, output_file, api_key=None):
    """Fetch and display the complete XML response from ClinVar."""
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    
    params = {
        "db": "clinvar",
        "rettype": "vcv",
        "is_variationid": "true",
        "id": clinvar_id,
        "from_esearch": "true"
    }
    if api_key:
        params["api_key"] = api_key
    
    output_file.write(f"Fetching ClinVar XML for ID: {clinvar_id}\n")
    output_file.write(f"URL: {url}\n")
    output_file.write(f"Parameters: {params}\n")
    output_file.write("-" * 80 + "\n")
    
    try:
        time.sleep(0.5)
        response = requests.get(url, params=params, timeout=15)
        
        if response.status_code == 200:
            output_file.write("-" * 80 + "\n")
            
            # Show raw XML (pretty printed)
            output_file.write("COMPLETE XML RESPONSE:\n")
            output_file.write("-" * 80 + "\n")
            pretty_xml = pretty_print_xml(response.content.decode('utf-8'))
            output_file.write(pretty_xml)

            return response.content
            
        else:
            output_file.write(f"ERROR: HTTP {response.status_code}\n")
            output_file.write(f"Response: {response.text}\n")
            return None
            
    except Exception as e:
        output_file.write(f"EXCEPTION: {e}\n")
        return None


def extract_variant_data_from_excel(excel_path, proband_id, variant_num):
    """
    Extract variant data (gene, cDNA, protein) from Excel file for a specific proband and variant.
    
    Args:
        excel_path: Path to Excel file
        proband_id: Proband identifier (value in "New ID" column)
        variant_num: Variant number (1-5)
    
    Returns:
        tuple: (gene, cdna, protein) or (None, None, None) if not found
    """
    try:
        df = pd.read_excel(excel_path, dtype=str)
    except Exception as e:
        print(f"Error reading Excel file {excel_path}: {e}")
        return None, None, None
    
    # Check if required columns exist
    required_cols = ["New ID", f"Gene_{variant_num}", f"cDNA_{variant_num}", f"Protein_{variant_num}"]
    missing_cols = [col for col in required_cols if col not in df.columns]
    if missing_cols:
        print(f"Missing columns in Excel: {missing_cols}")
        return None, None, None
    
    # Find the row with the matching proband ID
    df = df.fillna("")
    matching_rows = df[df["New ID"] == proband_id]
    
    if matching_rows.empty:
        print(f"Proband ID '{proband_id}' not found in Excel file")
        return None, None, None
    
    # Get the first matching row
    row = matching_rows.iloc[0]
    
    gene = row.get(f"Gene_{variant_num}", "").strip()
    cdna = row.get(f"cDNA_{variant_num}", "").strip()
    protein = row.get(f"Protein_{variant_num}", "").strip()
    
    # Convert empty strings to None
    gene = gene if gene else None
    cdna = cdna if cdna else None
    protein = protein if protein else None
    
    return gene, cdna, protein


def main():
    parser = argparse.ArgumentParser(description="Inspect ClinVar XML data for variants from Excel files.")
    parser.add_argument("--proband", required=True, help="Proband ID (value in 'New ID' column)")
    parser.add_argument("--variant", type=int, required=True, choices=range(1, 6), 
                        help="Variant number (1-5)")
    parser.add_argument("--excel", required=True, help="Path to Excel file")
    
    args = parser.parse_args()
    
    # Load API key if available
    api_key = None
    try:
        with open("pos_database_tools/credentials/ncbi_credentials.yaml", "r") as f:
            creds = yaml.safe_load(f)
            api_key = creds.get("ncbi", {}).get("api_key")
    except Exception as e:
        print(f"\nCould not load API credentials: {e}. Proceeding without API key.")
    
    # Extract variant data from Excel
    excel_name = Path(args.excel).name
    print(f"\nExtracting data for proband {args.proband}, variant {args.variant} from {excel_name}")
    gene, cdna, protein = extract_variant_data_from_excel(args.excel, args.proband, args.variant)
    
    if not any([gene, cdna, protein]):
        print("\nError: No variant data found for the specified proband and variant number")
        return
    
    print(f"\nFound variant data: Gene={gene}, cDNA={cdna}, Protein={protein}")
    
    # Search for ClinVar ID
    print("\nSearching ClinVar...")
    clinvar_ids = search_clinvar_for_variant(gene, cdna, protein, api_key)
    
    if not clinvar_ids:
        print("\nNo ClinVar IDs found for this variant")
        return
    
    clinvar_id = clinvar_ids[0]
    
    # Create output file
    output_filename = f"existing_files/clinvar_responses/clinvarXMLresult_{args.proband}_v{args.variant}.txt"
    
    with open(output_filename, 'w', encoding='utf-8') as output_file:
        output_file.write("ClinVar XML Inspector\n")
        output_file.write("-" * 80 + "\n")
        output_file.write(f"Proband ID: {args.proband}\n")
        output_file.write(f"Variant: {args.variant}\n")
        output_file.write(f"Excel file: {excel_name}\n")
        output_file.write(f"Gene: {gene}\n")
        output_file.write(f"cDNA: {cdna}\n")
        output_file.write(f"Protein: {protein}\n")
        output_file.write(f"ClinVar IDs found: {clinvar_ids}\n")
        output_file.write("-" * 80 + "\n\n")
        
        # Fetch and display the complete XML
        xml_content = fetch_and_show_clinvar_xml(clinvar_id, output_file, api_key)
        
        if xml_content:
            output_file.write("\nXML retrieval completed!\n")
        else:
            output_file.write("\nFailed to retrieve XML data.\n")
    
    print(f"Results saved to {output_filename}\n")
    print(f"Check the file to see the complete XML response and analysis.\n")


if __name__ == "__main__":
    main()