"""
Pre-processing tool
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Two-phase script for processing Excel files and support in the preprocessing.

Phase 1: Convert Excel to YAML
- Takes an Excel file as input
- Converts it to a structured YAML file
- User can then manually add comment tags (#INCLUDE_VARIANTS, #INCLUDE_MAIN, #INCLUDE_PS)

Phase 2: Process tagged YAML to JSON
- Takes the tagged YAML file as input
- Extracts keys based on comment tags
- Generates structured JSON output

Usage:
  Phase 1: python explore_yaml_from_excel.py --excel /path/to/file.xlsx --yaml_output /path/to/output.yaml
  Phase 2: python explore_yaml_from_excel.py --yaml /path/to/tagged.yaml --json_output /path/to/output.json
"""


import argparse
import json
from pathlib import Path
import pandas as pd
from ruamel.yaml import YAML
from ruamel.yaml.comments import CommentedMap, CommentedSeq

def excel_to_yaml(excel_path, yaml_output_path):
    """
    Phase 1: Convert Excel file to YAML format (single sheet, flat structure)
    """
    try:
        df = pd.read_excel(excel_path)
        
        # Create a simple flat structure with just the column names
        # This creates a YAML with column names as keys
        data = {}
        for column in df.columns:
            data[column] = ""
        
        # Write to YAML
        yaml = YAML()
        yaml.preserve_quotes = True
        yaml.default_flow_style = False
        yaml.width = 4096  # Prevent line wrapping
        
        with open(yaml_output_path, 'w') as f:
            yaml.dump(data, f)
        
        print(f"Excel file converted to YAML: {yaml_output_path}")
        print("Add comment tags (#INCLUDE_VARIANTS, #INCLUDE_MAIN, #INCLUDE_PS) to the YAML file")
        print("Then run Phase 2 with the --yaml argument\n")
        
        return True
        
    except Exception as e:
        print(f"Error converting Excel to YAML: {e}")
        return False

def extract_keys_by_tag(yaml_path):
    """
    Phase 2: Extract keys from YAML based on comment tags
    """
    keys_by_tag = {
        'VARIANTS': [],
        'MAIN': [],
        'SPECIFIC': [],
        'EXCEL_HEADERS': []
    }

    yaml = YAML()
    yaml.preserve_quotes = True

    try:
        with open(yaml_path, 'r') as f:
            data = yaml.load(f)
    except Exception as e:
        print(f"Error loading YAML file: {e}")
        return None

    def walk(node, path=None):
        if path is None:
            path = []
        if isinstance(node, CommentedMap):
            for key in node:
                keys_by_tag['EXCEL_HEADERS'] = list(node.keys())
                key_path = path + [str(key)]
                # Check for comment on this key
                comment = None
                if node.ca.items.get(key):
                    # Inline comment
                    if node.ca.items[key][2]:
                        comment = node.ca.items[key][2].value.strip()
                    # Preceding comment
                    elif node.ca.items[key][0]:
                        comment = node.ca.items[key][0].value.strip()
                full_path = '.'.join(key_path)
                if comment:
                    if 'INCLUDE_VARIANTS' in comment:
                        keys_by_tag['VARIANTS'].append(full_path)
                    elif 'INCLUDE_MAIN' in comment:
                        keys_by_tag['MAIN'].append(full_path)
                    elif 'INCLUDE_PS' in comment:
                        keys_by_tag['SPECIFIC'].append(full_path)
                # If no comment , means its just the parent key of a needed subkey 
                walk(node[key], key_path)
        elif isinstance(node, CommentedSeq):
            for idx, item in enumerate(node):
                item_path = path + [str(idx)]
                walk(item, item_path)
        # For scalars, nothing to do

    walk(data)
    return keys_by_tag

def yaml_to_json(yaml_path, json_output_path):
    """
    Phase 2: Process tagged YAML and generate structured JSON
    """
    try:
        keys_by_tag = extract_keys_by_tag(yaml_path)
        if keys_by_tag is None:
            return False
        with open(json_output_path, "w") as f:
            json.dump(keys_by_tag, f, indent=4)
        
        print(f"Extracted keys written to {json_output_path}\n")
        
        return True
        
    except Exception as e:
        print(f"Error processing YAML to JSON: {e}")
        return False

def main():
    parser = argparse.ArgumentParser(
        description="Two-phase Excel/YAML processing script",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  Phase 1 - Convert Excel to YAML:
    python explore_yaml_from_excel.py --excel data.xlsx --yaml_output data.yaml
    
  Phase 2 - Process tagged YAML to JSON:
    python explore_yaml_from_excel.py --yaml data_tagged.yaml --json_output keys.json
        """
    )
    
    # Phase 1 arguments
    parser.add_argument("--excel", help="Path to Excel file to convert to YAML (Phase 1)")
    parser.add_argument("--yaml_output", help="Output path for YAML file (Phase 1)")
    # Phase 2 arguments  
    parser.add_argument("--yaml", help="Path to tagged YAML file to process (Phase 2)")
    parser.add_argument("--json_output", help="Output path for JSON file (Phase 2)")
    
    args = parser.parse_args()

    # Validate arguments
    phase1_args = bool(args.excel and args.yaml_output)
    phase2_args = bool(args.yaml and args.json_output)
    
    if not phase1_args and not phase2_args:
        parser.error("Must specify either Phase 1 (--excel + --yaml_output) or Phase 2 (--yaml + --json_output) arguments")
    
    if phase1_args and phase2_args:
        parser.error("Cannot run both phases simultaneously. Run them separately.")
    
    # Execute appropriate phase
    if phase1_args:
        print("\n=== PHASE 1: Converting Excel to YAML ===")
        if not Path(args.excel).exists():
            print(f"Error: Excel file does not exist: {args.excel}")
            return
        
        excel_to_yaml(args.excel, args.yaml_output)

    elif phase2_args:
        print("\n=== PHASE 2: Processing tagged YAML to JSON ===")
        if not Path(args.yaml).exists():
            print(f"Error: YAML file does not exist: {args.yaml}")
            return
        
        yaml_to_json(args.yaml, args.json_output)

if __name__ == "__main__":
    main()