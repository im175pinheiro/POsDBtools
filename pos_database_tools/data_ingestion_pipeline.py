"""
Data ingestion pipeline for POs database
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Processes compressed patient analysis folders, extracts variant data, and populates multiple database relations for traceability and analysis. 
Handles decompression, JSON parsing, error management, and batch database insertion for large-scale genomic data.
"""
import argparse
import datetime
from itertools import islice
from pathlib import Path

import pymysql
import yaml

from . import platforms
from .common import empty_to_none
from .tools import shared_log


def populate_database(cursor, connection, data, platform_table_name):
    """
    Generic function to populate all database tables using data from platform processor.
    Args:
        cursor: Active database cursor.
        connection: Active database connection.
        proband_data: List of dicts for Probands table.
        platform_table_name: Name of the platform-specific table.
    """
    for case in data:
        # Insert Probands
        proband = data[case]["proband_data"]
        columns = ', '.join(proband.keys())
        placeholders = ', '.join(['%s'] * len(proband))
        values = [empty_to_none(v) for v in proband.values()]
        cursor.execute(f"INSERT INTO Probands ({columns}) VALUES ({placeholders})", values)
        proband_id = cursor.lastrowid

        variant_idx = []

        # Insert Variants
        # Gets the existing variant_ID if found, otherwise, inserts a new record
        for variant in data[case].get("variant_data", {}):
            columns = ', '.join(variant.keys())
            placeholders = ', '.join(['%s'] * len(variant))
            values = [empty_to_none(v) for v in variant.values()]
            vcf_shorthand = variant.get('vcf_shorthand')
            hgnc_ids = variant.get('hgnc_ids')
            if vcf_shorthand:
                cursor.execute("SELECT variant_ID FROM Variants WHERE vcf_shorthand = %s AND hgnc_ids = %s", (vcf_shorthand, hgnc_ids))
                existing = cursor.fetchone()
                if existing:
                    var_id = existing[0]
                else:
                    cursor.execute(f"INSERT INTO Variants ({columns}) VALUES ({placeholders})", values)
                    var_id = cursor.lastrowid
            variant_idx.append(var_id)

        main_idx = []

        # Insert Main
        for i, main in enumerate(data[case].get("main_data", {})):
            main['proband_ID'] = proband_id
            main['variant_ID'] = variant_idx[i]
            columns = ', '.join(main.keys())
            placeholders = ', '.join(['%s'] * len(main))
            values = [empty_to_none(v) for v in main.values()]
            cursor.execute(f"INSERT INTO Main ({columns}) VALUES ({placeholders})", values)
            main_idx.append(cursor.lastrowid)

        # Insert platform-specific data
        for i, platform in enumerate(data[case].get("platform_data", {})):
            platform['ID'] = main_idx[i]
            columns = ', '.join(platform.keys())
            placeholders = ', '.join(['%s'] * len(platform))
            values = [empty_to_none(v) for v in platform.values()]
            cursor.execute(f"INSERT INTO {platform_table_name} ({columns}) VALUES ({placeholders})", values)
    connection.commit()

def extract(file_path, cursor, connection, platform, limit = None):

    """
    Data extraction and insertion engine.

    Processes a single file, using the platform-specific processor and populates all db tables.

    Args:
        file_path (Path): Path to the file to be processed.
        cursor (pymysql.cursors.Cursor): Active database cursor for executing SQL queries.
        connection (pymysql.connections.Connection): MySQL connection instance.
        platform: Platform the data originates from.
        limit (int, optional): Limit parameter to pass to platform processor

    Returns:
        None
    """
    if hasattr(platform, "Processor"):
        platform_processor = platform.Processor()
    else:
        shared_log.logger.critical(f"[!] Platform '{platform}' does not have a Processor() defined.")
        raise

    platform_table_name = getattr(platform, 'PLATFORM_TABLE_NAME', None)
    if not platform_table_name:
        shared_log.logger.critical(f"[!] Platform table name not found for platform {platform}.")
        raise

    file_path = Path(file_path).resolve()
    shared_log.logger.info(f"/// Processing file {file_path.name} \\\\\\ ")

    # Use platform_processor to process the file and get data for all tables
    # Try to pass the limit parameter, fall back to no parameter if it simply doesnt take it
    try:
        data = platform_processor.process_file(file_path, limit=limit)
    except TypeError:
        # Processor doesn't accept limit parameter, call without it
        data = platform_processor.process_file(file_path)
    if data is None:
        shared_log.logger.error(f"[!] No data returned from processor for {file_path}")
        return
    
    populate_database(cursor, connection, data, platform_table_name)
    shared_log.logger.info(f"\\\\\\ {file_path.name} processed successfully /// ")

def chunked_iterable(iterable, size):
    """
    Yields successive chunks of a given size from an iterable.

    Args:
        iterable (iterable): The input iterable to be chunked.
        size (int): The size of each chunk.

    Yields:
        list: A chunk of the iterable.

    Example:
        >>> list(chunked_iterable(range(10), 3))
        [[0, 1, 2], [3, 4, 5], [6, 7, 8], [9]]
    """
    iterable = iter(iterable)
    while True:
        chunk = list(islice(iterable, size))
        if not chunk:
            break
        yield chunk


def main():
    """
    Main entry point for database data ingestion.

    Establishes database connection, reads configuration and credentials, and processes file(s) to populate all relations.
    If the basedir contains multiple proband-level files, batch processing is used to optimize performance.

    Args:
        None (arguments parsed via argparse).

    Returns:
        None
    """
    parser = argparse.ArgumentParser(description="Process raw data from a given directory and insert info into all database relations. Processes ONE platform at a time.")
    parser.add_argument("--basedir", required=True, help="Path to directory containing raw source files (e.g., P_*.tar.gz; variantdata.xlsx).")
    parser.add_argument(
        '--platform', 
        choices=platforms.__all__,
        default=platforms.__all__[0],
        help="Choose the platform the data originates from (default: the first platform configured on platforms folder).")
    parser.add_argument(
        '--log_name',
        type=str,
        help="Base name of the log file (default: ingest_<platform>_<date>_<hour>.log in logs folder).",
    )
    parser.add_argument(
        "--db_config",
        type=str,
        default="pos_database_tools/credentials/db_config.yaml",
        help="Path to YAML file with DB configuration (default: credentials/db_config.yaml)",
    )
    parser.add_argument(
        "--txt_path",
        type=str,
        help="Path to the cases list file (optional, useful for large directories working with multiple files).",
    )
    parser.add_argument(
        "--limit",
        type=int,
        help="Useful for testing. Maximum number of items to process (files for when basedir contains multiple proband-level files, items for when the basedir has the platform information aggregated) .",
    )
    args = parser.parse_args()

    platform = getattr(platforms, args.platform)
    if not platform:
        shared_log.logger.critical(f"[!] Platform '{args.platform}' is not supported.")
        raise

    # Set up logging - always create a log file, never to stdout
    if args.log_name:
        log_basename = args.log_name
    else:
        # Generate default log name: ingest_platform_hour_date.log
        current_time = datetime.now()
        log_basename = f"ingest_{args.platform}_{current_time.strftime('%H%M')}"
    
    shared_log.logger = shared_log.Logging(basename=log_basename, foldername="logs", console=False, log_level='INFO').get_logger()
    shared_log.logger.info("Running the main function.")
    
    # Load DB configuration from YAML for security
    with open(args.db_config, "r") as file:
        config = yaml.safe_load(file)
    db_config = config["database"]

    connection = None
    try:
        connection = pymysql.connect(
            host=db_config["host"],
            port=db_config["port"],
            user=db_config["user"],
            password=db_config["password"],
            database=db_config["name"],
            charset="utf8mb4",
        )
        cursor = connection.cursor()

        # Let the platform processor discover and handle its own files
        if hasattr(platform, "Processor"):
            platform_processor = platform.Processor()
            if hasattr(platform_processor, "discover_files"):
                
                if args.txt_path:
                    file_paths=platform_processor.discover_files(args.basedir, args.txt_path)
                else:
                    file_paths=platform_processor.discover_files(args.basedir)

                shared_log.logger.info(f"Discovered {len(file_paths)} files.")

                # For platforms that work with multiple files (multiple proband-level P_*.tar.gz files), limit the file count
                # For platforms that work with single files (single excel from PMID_32885271), the limit will be handled inside the processor
                if hasattr(platform_processor, 'uses_file_limit') and platform_processor.uses_file_limit and args.limit and len(file_paths) > args.limit:
                    file_paths= file_paths[:args.limit]
                    shared_log.logger.info(f"Limited to first {args.limit} files for testing.")

                
                shared_log.logger.info(f"Now processing {len(file_paths)} files.")

                batch_size = 1000
                #Process files in batches
                for batch in chunked_iterable(file_paths, batch_size):
                    for file_path in batch:
                        extract(file_path, cursor, connection, platform, args.limit)
                        
            
            else:
                shared_log.logger.critical(f"[!] Platform Processor does not have a discover_files() method.")
                raise AttributeError("Platform processor must implement discover_files() method. ")
        
        else:
            shared_log.logger.critical(f"[!] Platform '{platform}' does not have a Processor() defined.")
            raise AttributeError("Platform must have a Processor class. ")


    except pymysql.MySQLError as e:
        shared_log.logger.critical(f"[!] Database error: {e}")

    finally:
        if connection:
            cursor.close()
            connection.close()
        shared_log.logger.info("Connection Closed.")

if __name__ == '__main__':
    main()