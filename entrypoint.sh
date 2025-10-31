#!/bin/bash
set -e  # Exit immediately if a command fails

# ----------------------------
# Load environment variables
# ----------------------------
if [ -f .env ]; then
    echo "Loading environment variables from .env"
    set -a; source .env; set +a
fi

# ----------------------------
# Default paths and variables
# ----------------------------
# Use defaults if not defined in .env
DB_CONFIG=${DB_CONFIG:-pos_database_tools/credentials/db_config.yaml}
HGNC_DATA_DIR=${HGNC_DATA_DIR:-existing_files/hgnc}
RUN_FULL_SETUP=${RUN_FULL_SETUP:-1}


# ----------------------------
# Conditional setup based on RUN_FULL_SETUP
# ----------------------------
if [ "$RUN_FULL_SETUP" = "1" ]; then
    echo "Running database schema creation..."
    python -m pos_database_tools.create_database_schema --log_name create_play.log --db_config "$DB_CONFIG"

    echo "Running data ingestion pipeline..."
    python -m pos_database_tools.data_ingestion_pipeline \
        --basedir pos_database_tools/datasets/pmid_32885271_Data \
        --platform pmid_32885271 \
        --db_config "$DB_CONFIG" \
        --log_name ingest_play.log \
        --limit 10

    echo "Starting Shiny app..."
    cd pos_database_tools/gui_shiny
    # Set absolute paths for HGNC data and configuration directories
    export HGNC_DATA_DIR=/app/existing_files/hgnc
    export DB_CONFIG=/app/pos_database_tools/credentials/db_config.yaml
    shiny run --host 0.0.0.0 --port 8000 app.py
else
    echo "RUN_FULL_SETUP=0 detected, skipping schema creation, ingestion, and Shiny app."
fi