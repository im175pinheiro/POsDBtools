"""
POs Database Schema Creation Script
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Initializes the POs database, defining tables for variant and analysis data,
web interface integration, and platform-specific details.
Database creation and each table creation is checked and logged individually.
"""


import argparse

import pymysql
import yaml

from . import platforms
from .common import MAIN, PROBANDS, VARIANTS
from .tools import shared_log


def load_db_config(config_path):
    """
    Load database configuration from a YAML file.

    Args:config_path (str): Path to the YAML config file.
    Returns:
        dict: Database configuration dictionary.
    """
    with open(config_path, "r") as file:
        config = yaml.safe_load(file)
    return config["database"]


def connect_to_db(db_config):
    """
    Connect to the MariaDB server and verify connection.

    Args:
        db_config (dict): Database configuration dictionary.
    Returns:
        tuple: Connection and cursor objects.
    """
    try:
        conn = pymysql.connect(
            host=db_config["host"],
            port=db_config["port"],
            user=db_config["user"],
            password=db_config["password"],
            charset="utf8mb4",
        )
        cursor = conn.cursor()
        cursor.execute("SELECT 1;")
        shared_log.logger.info("Successfully connected to MariaDB.")
        return conn, cursor
    except pymysql.MySQLError as e:
        shared_log.logger.error(f"Database connection failed: {e}")
        raise SystemExit("Exiting: Unable to connect to MariaDB.")


def create_database(cursor, db_config):
    """
    Create the database if it does not exist and switch to it.
    Logs whether the database already exists or was created.

    Args:
        cursor: Database cursor.
        db_config (dict): Database configuration dictionary.
    """
    db_name = db_config['name']
    cursor.execute("SHOW DATABASES LIKE %s;", (db_name,))
    if cursor.fetchone():
        shared_log.logger.info(f"Database '{db_name}' already exists.")
    else:
        cursor.execute(f"CREATE DATABASE {db_name};")
        shared_log.logger.info(f"Database '{db_name}' created successfully.")
    cursor.execute(f"USE {db_name};")


def dict_to_columns(definition, parent_key=""):
    """
    Convert a dictionary to SQL column definitions, flattening nested dicts.

    Args:
        definition (dict): Dictionary with column definitions.
        parent_key (str): Prefix for nested keys.
    Returns:
        list: List of SQL column definition strings.
    """
    columns = []
    for key, value in definition.items():
        col_name = f"{parent_key}_{key}" if parent_key else key

        if isinstance(value, dict):
            # Recursively flatten nested dict
            columns.extend(dict_to_columns(value, parent_key=col_name))
        elif isinstance(value, list):
            columns.append(f"{col_name} JSON DEFAULT NULL")
        else:
            columns.append(f"{col_name} {value} DEFAULT NULL")

    return columns


def columns_sql(columns_list):
    """
    Join SQL column definitions into a single string.

    Args:
        columns_list (list): List of SQL column definition strings.
    Returns:
        str: Joined SQL definition.
    """
    return ",\n        ".join(columns_list)


def check_table(cursor, table_name):
    """
    Check if a table exists in the current database.

    Args:
        cursor: Database cursor.
        table_name (str): Name of the table to check.
    Returns:
        bool: True if table exists, False otherwise.
    """
    cursor.execute("SHOW TABLES LIKE %s;", (table_name,))
    return cursor.fetchone() is not None


def create_tables(cursor):
    """
    Create all required tables in the database in the correct order.

    Notes on constraints:
    - Named FKs improve readability (good practice).
    - ON DELETE/UPDATE CASCADE ensures referential integrity.
    - UNIQUE(proband_ID, variant_ID, transcript) prevents duplicate variant-analysis pairs for the same transcript.
    - Indexes added to accelerate joins and lookups.

    Args:
        cursor: Database cursor.
    """

    # Probands table
    if check_table(cursor, "Probands"):
        shared_log.logger.info("Table 'Probands' already exists.")
    else:
        probands_cols = columns_sql(dict_to_columns(PROBANDS))
        cursor.execute(
            f"""
            CREATE TABLE Probands (
                proband_ID INT NOT NULL PRIMARY KEY AUTO_INCREMENT,
                {probands_cols},
                INDEX idx_proband_name (proband_name)
            );
            """
        )
        shared_log.logger.info("Table 'Probands' created successfully.")

    # Variants table
    if check_table(cursor, "Variants"):
        shared_log.logger.info("Table 'Variants' already exists.")
    else:
        variants_cols = columns_sql(dict_to_columns(VARIANTS))
        cursor.execute(f"""
            CREATE TABLE Variants (
                variant_ID INT NOT NULL PRIMARY KEY AUTO_INCREMENT,
                {variants_cols},
                INDEX idx_variants_vcf_shorthand (vcf_shorthand)
            );
        """)
        shared_log.logger.info("Table 'Variants' created successfully.")


    if check_table(cursor, "Main"):
        shared_log.logger.info("Table 'Main' already exists.")
    else:
        main_cols = columns_sql(dict_to_columns(MAIN))
        cursor.execute(f"""
            CREATE TABLE Main (
                ID INT NOT NULL PRIMARY KEY AUTO_INCREMENT,
                proband_ID INT,
                variant_ID INT,
                {main_cols},
                CONSTRAINT FK_MainProband FOREIGN KEY (proband_ID) REFERENCES Probands(proband_ID) ON DELETE CASCADE ON UPDATE CASCADE,
                CONSTRAINT FK_MainVar FOREIGN KEY (variant_ID) REFERENCES Variants(variant_ID) ON DELETE CASCADE ON UPDATE CASCADE,
                CONSTRAINT UQ_ProbVar UNIQUE (proband_ID, variant_ID, transcript),
                INDEX idx_main_probandid (proband_ID),
                INDEX idx_main_varid (variant_ID)
            );
        """)

        shared_log.logger.info("Table 'Main' created successfully.")

    # Platform-specific tables
    for p in platforms.__all__:
        platform = getattr(platforms, p)
        if check_table(cursor, platform.PLATFORM_TABLE_NAME):
            shared_log.logger.info(f"Table '{platform.PLATFORM_TABLE_NAME}' already exists.")
        else:
            platform_cols = columns_sql(dict_to_columns(platform.PLATFORM_TABLE_COLS))
            # create unique constraint name for each platform table
            constrain_name=f"FK_{platform.PLATFORM_TABLE_NAME}_Main"
            cursor.execute(f"""
                CREATE TABLE {platform.PLATFORM_TABLE_NAME} (
                    ID INT NOT NULL PRIMARY KEY,
                    {platform_cols},
                    CONSTRAINT {constrain_name} FOREIGN KEY (ID) REFERENCES Main(ID) ON DELETE CASCADE ON UPDATE CASCADE
                );
            """)
            shared_log.logger.info(f"Table '{platform.PLATFORM_TABLE_NAME}' created successfully.")


def close_connection(cursor, conn):
    """
    Close the database cursor and connection.

    Args:
        cursor: Database cursor.
        conn: Database connection.
    """
    cursor.close()
    conn.close()
    shared_log.logger.info("Database POs setup completed.")


def main():
    """
    Main entry point for the script. Parses arguments and runs setup steps.
    """
    parser = argparse.ArgumentParser()
    parser.add_argument(
        '--log_name',
        type=str,
        help="Base name of the log file (default: log to stdout).",
    )
    parser.add_argument(
        "--db_config",
        type=str,
        default="pos_database_tools/credentials/db_config.yaml",
        help="Path to YAML file with DB configuration (default: credentials/db_config.yaml)",
    )
    args = parser.parse_args()
    if args.log_name:
        shared_log.logger = shared_log.Logging(basename=args.log_name, foldername="logs", console=False,  log_level='INFO').get_logger()

    db_config = load_db_config(args.db_config)
    conn, cursor = connect_to_db(db_config)
    create_database(cursor, db_config)
    create_tables(cursor)
    close_connection(cursor, conn)


if __name__ == "__main__":
    main()
