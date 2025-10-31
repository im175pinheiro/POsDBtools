"""
ClinVar XML API Module
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

This module provides methods for extracting variant data from ClinVar
using the XML API, which is more reliable than the JSON API and provides all needed fields.
"""

import argparse
import html
import json
import time
import xml.etree.ElementTree as ET
import requests
from . import shared_log

        

def search_clinvar_for_variant(gene, cdna, protein, api_key=None):
    """Search for the ClinVar ID that corresponds to the variant data"""
    esearch_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"

    # Build the search term
    terms = []
    if gene:
        terms.append(f"{gene}[gene]")
    if cdna:
        terms.append(f"{cdna}[cdna]")
    if protein:
        terms.append(f"{protein}[protein]")

    if not terms:
        shared_log.logger.warning("ClinVar XML: No search terms provided.")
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
        shared_log.logger.warning(f"ClinVar XML search failed: {e}")
        return []


def fetch_clinvar_xml_details(clinvar_id, api_key=None):
    """Fetch detailed variant data from ClinVar using XML API for a given ClinVar ID."""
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
    
    sleep_time, tries = 1, 0

    while tries < 5:
        try:
            time.sleep(0.5)
            response = requests.get(url, params=params, timeout=15)
            if response.status_code == 200:
                root = ET.fromstring(response.content)

                # Initialize variables already inside the dictionary we want to return
                clinvar_data = {
                    "chromosome" : None,
                    "start" : None,
                    "stop" : None,
                    "reference" : None,
                    "alternate" : None,
                    "type" : None,
                    "transcript" : None,
                    "dbSNP" : None,
                    "effect" : None,
                    "ClinVar_Id": None,
                    "assessment": None,
                }

                # Get data from VariationArchive (root level)
                variation_archive = root.find(".//VariationArchive")
                if variation_archive is not None:
                    # Get the data from its attributes
                    clinvar_data["ClinVar_Id"] = variation_archive.get("VariationID")
                    clinvar_data["type"] = variation_archive.get("VariationType")

                    # Get transcript from VariationName (NM_007194.4(CHEK2):c.1423T>A)
                    variation_name = variation_archive.get("VariationName", "")
                    if variation_name and "(" in variation_name:
                        clinvar_data["transcript"] = variation_name.split("(")[0].strip()

                # Get info from current status and is on display
                for seq_loc in root.findall(".//SequenceLocation"):
                    if (seq_loc.get("forDisplay") == "true" and seq_loc.get("AssemblyStatus") == "current"):
                        clinvar_data["chromosome"] = seq_loc.get("Chr")
                        clinvar_data["start"] = seq_loc.get("start")
                        clinvar_data["stop"] = seq_loc.get("stop")
                        clinvar_data["reference"] = seq_loc.get("referenceAlleleVCF")
                        clinvar_data["alternate"] = seq_loc.get("alternateAlleleVCF")
                        break
                
                # Variant type backup if not in VariationArchive - use text directly 
                if not clinvar_data["type"]:
                    var_type_backup = root.find(".//VariantType")
                    if var_type_backup is not None:
                        clinvar_data["type"] = var_type_backup.text
                
                # dbSNP from XRef with Type rs
                # elements names XRef that have a specific attribute (use @ to identify each and [] to separate them) 
                for xref in root.findall(".//XRef[@Type='rs'][@DB='dbSNP']"):
                    db_id = xref.get("ID")
                    if db_id:
                        if db_id.startswith("rs"):
                            clinvar_data["dbSNP"] = db_id
                        else:
                            clinvar_data["dbSNP"] = f"rs{db_id}"
                        break
                
                # Get effect from MolecularConsequence
                molecular_consequence = root.find(".//MolecularConsequence[@DB='SO']")
                if molecular_consequence is not None:
                    clinvar_data["effect"] = molecular_consequence.get("Type")
                
                # Get assessment from the first Comment element in ClinicalAssertion
                first_comment = root.find(".//ClinicalAssertion//Comment")
                if first_comment is not None and first_comment.text:
                    clinvar_data["assessment"] = html.unescape(first_comment.text.strip())
                
                # Normalize variant type for VCF shorthand generation
                if clinvar_data["type"]:

                    # For deletions and duplications, set reference and alternate to None
                    if clinvar_data["type"].lower() in ["deletion", "duplication"]:
                        clinvar_data["reference"] = None
                        clinvar_data["alternate"] = None
                    # For indel, set reference to None
                    elif clinvar_data["type"].lower() in ["indel", "insertion"]:
                        clinvar_data["reference"] = None
                return clinvar_data
            
            else:
                shared_log.logger.warning(f"ClinVar XML API error fetching data for ClinVar ID {clinvar_id}: {response.status_code}")
        
        except Exception as e:
            shared_log.logger.warning(f"ClinVar XML API error during extraction for ClinVar ID {clinvar_id}: {e}")
        
        tries += 1
        if tries < 5:
            time.sleep(sleep_time)
            sleep_time *= 2
    
    shared_log.logger.error(f"ClinVar XML API: Failed to fetch data for ClinVar ID {clinvar_id}")
    return {}


def fetch_clinvar_xml_data(gene, cdna, protein, api_key=None):
    """
    Main function to fetch ClinVar variant data using XML API.
    Returns a dictionary with variant information or empty dict if not found.
    """
    
    clinvar_ids = search_clinvar_for_variant(gene, cdna, protein, api_key)

    if not clinvar_ids:
        shared_log.logger.warning("ClinVar XML: No ClinVar records found")
        return {}
    
    # Try to get details from the first match
    clinvar_id = clinvar_ids[0]
    # Fetch detailed information
    clinvar_data = fetch_clinvar_xml_details(clinvar_id, api_key)

    if clinvar_data and any(clinvar_data.values()):
        return clinvar_data
    else:
        return {}


def main():
    parser = argparse.ArgumentParser(description="Fetch ClinVar variant data using the XML API.")
    parser.add_argument("--gene", required=True, help="Gene symbol (e.g. BRCA1)")
    parser.add_argument("--cdna", required=False, help="cDNA change (e.g. c.68_69delAG)")
    parser.add_argument("--output", required=True, help="Output JSON file path")
    parser.add_argument("--protein", required=False, help="Protein change (e.g. p.Glu23Valfs)")
    parser.add_argument("--api_key", required=False, help="NCBI API key (optional)")
    parser.add_argument("--log_name", required=False, default=None, help="Base name of the log file (default: log to stdout)."
    )
    args = parser.parse_args()

    if args.log_name:
        shared_log.logger = shared_log.Logging(basename=args.log_name, foldername="logs").get_logger()

    result = fetch_clinvar_xml_data(args.gene, args.cdna, args.protein, args.api_key)
    if result:
        shared_log.logger.info(f"ClinVar data fetched for gene {args.gene}, cdna {args.cdna}, protein {args.protein}")
        with open(args.output, "w") as f:
            json.dump(result, f, indent=4)
            shared_log.logger.info(f"ClinVar data written to {args.output}")
    else:
        shared_log.logger.error("No ClinVar data found for the provided input.")

if __name__ == "__main__":
    main()


