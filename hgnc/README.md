# HGNC Mapper

## Overview
This Python script provides mapping between gene symbols (including aliases) and HGNC IDs using the official HGNC dataset. It can also map HGNC IDs back to gene symbols. The script downloads and caches the HGNC dataset, and supports both command-line and module usage.

## Features
- Downloads and caches the latest HGNC dataset automatically
- Supports custom cache data directory via `.env` file (`HGNC_DATA_DIR`)
- Maps gene symbols or aliases to HGNC IDs
- Maps HGNC IDs to gene symbols
- Supports forced dataset updates
- Provides access to all HGNC data columns
- Logging to stdout or file

## Requirements
Ensure the following dependencies are installed before running the script:

- Python 3.7+
- [curl_cffi](https://pypi.org/project/curl-cffi/)
- [python-dotenv](https://pypi.org/project/python-dotenv/) (for .env support)
- [shared_log](http://localhost:3000/unilabs-genetics/log) (internal module)

## Usage

### Environment Configuration
You can set a custom directory for HGNC dataset cache by creating a `.env` file in the same directory as `hgnc_mapper.py`:
```
HGNC_DATA_DIR=/path/to/your/data/directory
```

### As a Standalone Script
Run the script with the required arguments:
```bash
python hgnc_mapper.py <QUERY> [--reverse] [--update] [--log_file <LOG_PATH>]
```

#### Positional Arguments:
- `QUERY`: The gene symbol/alias or HGNC ID to map.

#### Optional Arguments:
- `--reverse`: Perform HGNC-to-Gene mapping (HGNC ID → gene symbol)
- `--update`: Force update the HGNC dataset
- `--log_file`: Path to a log file (default: log to stdout)

Example:
```bash
python hgnc_mapper.py TP53
python hgnc_mapper.py HGNC:11998 --reverse
python hgnc_mapper.py BRCA1 --update --log_file hgnc.log
```

### As a Module
The script can also be used in a Python program:
```python
from hgnc import hgnc_mapper

hm = hgnc_mapper.HGNCMapper()
hgnc_id = hm.gene_to_hgnc("TP53")
gene_symbol = hm.hgnc_to_gene("HGNC:11998")
print(hgnc_id, gene_symbol)
```

## Additional Functionality
- `get_data_columns()`: Returns all available HGNC data columns
- `get_column_as_dict(column_name)`: Returns a dictionary of HGNC IDs to values for the specified column

## Notes
- The script will download the HGNC dataset on first run and cache it locally (in the directory specified by `HGNC_DATA_DIR` or next to the script).