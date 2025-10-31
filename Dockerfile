# ----------------------------
# Dockerfile for POs Database Tools Shiny Application
# ----------------------------

# Base image
FROM python:3.11-slim


# Set environment variables to avoid prompts and caching issues
ENV PYTHONDONTWRITEBYTECODE=1
ENV PYTHONUNBUFFERED=1

# Install system dependencies
RUN apt-get update && apt-get install -y \
    build-essential \
    curl \
    && rm -rf /var/lib/apt/lists/*

# Upgrade pip
RUN pip install --upgrade pip

# Set working directory in container
WORKDIR /app

# Copy requirements first to leverage Docker cache
COPY requirements.txt .

# Install Python dependencies
RUN pip install --no-cache-dir -r requirements.txt

# Copy project code into container
COPY . .

# Make entrypoint script executable
RUN chmod +x ./entrypoint.sh

# Use entrypoint script
ENTRYPOINT ["./entrypoint.sh"]