# Copyright (c) 2025 Alberto Pessoa
# MIT License - see LICENSE in this directory.

import os
from dotenv import load_dotenv
import json
import argparse
from datetime import datetime
from curl_cffi import requests
from log import shared_log


class HGNCMapper:
	HGNC_URL = "https://storage.googleapis.com/public-download-files/hgnc/json/json/hgnc_complete_set.json"

	def __init__(self, force_update=False, local_file=None):
		"""
		Initialize the HGNCMapper, downloading and loading data as necessary.
		"""
		load_dotenv(os.path.join(os.path.dirname(os.path.abspath(__file__)), '.env'))
		# HGNC_DATA_DIR wins; otherwise fall back to <repo>/data/hgnc so every
		# runtime artifact lives under the project's single data directory.
		hgnc_data_dir = os.getenv('HGNC_DATA_DIR')
		if not hgnc_data_dir:
			repo_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
			hgnc_data_dir = os.path.join(repo_root, 'data', 'hgnc')
		self.data_dir = hgnc_data_dir
		os.makedirs(self.data_dir, exist_ok=True)
		self.local_file = local_file
		self.gene_to_hgnc_data = None
		self.hgnc_to_gene_data = None
		self.data = None
		self.download_data(force_update=force_update, local_file=local_file)
		self.load_data()

	def _get_remote_mtime(self):
		"""
		Fetch the last modification time of the remote file.
		"""
		response = requests.head(self.HGNC_URL, impersonate="chrome")
		if response.status_code == 200:
			if 'Last-Modified' in response.headers:
				last_modified = response.headers['Last-Modified']
				return datetime.strptime(last_modified, '%a, %d %b %Y %H:%M:%S %Z')
			else:
				shared_log.logger.error("Last-Modified header is missing in the server response.")
				return None
		else:
			shared_log.logger.error(f"Failed to fetch headers. HTTP Status: {response.status_code}")
			return None

	def _generate_local_filename(self, remote_mtime):
		"""
		Generate the local filename based on the remote file's modification time.
		"""
		mtime_str = remote_mtime.strftime("%Y%m%d%H%M%S")
		return os.path.join(self.data_dir, f"hgnc_complete_set.{mtime_str}.json")

	def _set_local_mtime(self, file_path, mtime):
		"""
		Set the modification time of a local file to match the given datetime.
		"""
		mtime_epoch = mtime.timestamp()
		os.utime(file_path, (mtime_epoch, mtime_epoch))

	def download_data(self, force_update=False, local_file=None):
		"""
		Download the reference data if it doesn't exist locally or force_update is True.
		"""
		if local_file is None:
			remote_mtime = self._get_remote_mtime()
			if not remote_mtime:
				shared_log.logger.error("Failed to determine remote modification time.")
				return

			
			local_file = self._generate_local_filename(remote_mtime)

		if os.path.exists(local_file) and not force_update:
			shared_log.logger.info(f"Latest data already exists locally at {local_file}.")
			self.local_file = local_file
			return

		shared_log.logger.info(f"{'Updating' if force_update else 'Downloading'} reference data from HGNC...")
		response = requests.get(self.HGNC_URL, impersonate="chrome")
		if response.status_code == 200:
			with open(local_file, "wb") as f:
				f.write(response.content)
			# Set the local file's mtime to match the server's mtime
			self._set_local_mtime(local_file, remote_mtime)
			shared_log.logger.info(f"Data saved to {local_file}.")
			self.local_file = local_file
		else:
			shared_log.logger.error(f"Failed to download data. HTTP Status: {response.status_code}")

	def load_data(self):
		"""
		Load the HGNC dataset from the local JSON file and prepare both mappings.
		"""
		if not os.path.exists(self.local_file):
			shared_log.logger.error(f"HGNC dataset file {self.local_file} not found. Please download the data first.")
			return
		with open(self.local_file, "r") as f:
			self.data = json.load(f)

	def gene_to_hgnc(self, gene_symbol):
		"""
		Map a gene symbol or alias to an HGNC ID using the loaded data.
		"""
		if self.gene_to_hgnc_data is None:
			# Prepare Gene-to-HGNC mapping
			self.gene_to_hgnc_data = {}
			for entry in self.data["response"]["docs"]:
				hgnc_id = entry["hgnc_id"]
				aliases = entry.get("alias_symbol", []) + entry.get("prev_symbol", []) # Fetch aliases, default to empty list
				
				# Include aliases first
				for alias in aliases:
					self.gene_to_hgnc_data[alias] = hgnc_id

			for entry in self.data["response"]["docs"]:
				hgnc_id = entry["hgnc_id"]
				primary_symbol = entry["symbol"]
				
				# Include the primary gene symbol, if an alias aready exists as key, the id gets update.
				# This covers the case where a primary gene symbol is equal to an alias, and favors the gene symbol instead
				self.gene_to_hgnc_data[primary_symbol] = hgnc_id

			shared_log.logger.info(f"Loaded {len(self.gene_to_hgnc_data)} gene symbols and aliases for Gene-to-HGNC mapping.")

		output = self.gene_to_hgnc_data.get(gene_symbol, None)
		if output is None:
			shared_log.logger.warning(f"No HGNC ID found for gene symbol {gene_symbol}.")
		return output

	def hgnc_to_gene(self, hgnc_id):
		"""
		Map an HGNC ID to a gene symbol using the loaded data.
		"""
		if self.hgnc_to_gene_data is None:
			# Prepare HGNC-to-Gene mapping
			self.hgnc_to_gene_data = {entry["hgnc_id"]: entry["symbol"] for entry in self.data["response"]["docs"]}
			shared_log.logger.info(f"Loaded {len(self.hgnc_to_gene_data)} entries for HGNC-to-Gene mapping.")

		output = self.hgnc_to_gene_data.get(hgnc_id, None)
		if output is None:
			shared_log.logger.warning(f"No gene symbol found for HGNC ID {hgnc_id}.")
		return output
	
	def get_data_columns(self):
		"""
		Returns a list of the HGNC data keys to use as column_name in get_column_as_dict().
		"""

		for entry in self.data["response"]["docs"]:
			return sorted(list(entry.keys()))

	def get_column_as_dict(self, column_name):
		"""
		Returns a dictionary with hgnc_id as keys and the specified column as values.
		"""
		if column_name not in self.get_data_columns():
			shared_log.logger.error(f"Column '{column_name}' not found in the dataset.")
			return None

		return {entry["hgnc_id"]: entry[column_name] for entry in self.data["response"]["docs"] if column_name in entry}

def main():
	parser = argparse.ArgumentParser(description="Map between gene symbols and HGNC IDs.")
	parser.add_argument("query", type=str, help="The gene symbol or HGNC ID to map.")
	parser.add_argument("--reverse", action="store_true", help="Perform HGNC-to-Gene mapping instead of Gene-to-HGNC.")
	parser.add_argument("--update", action="store_true", help="Force update the HGNC dataset.")
	parser.add_argument("--log_file", type=str, help="Path to a log file (default: log to stdout).")

	args = parser.parse_args()

	if args.log_file:
		log_path = os.path.abspath(os.path.dirname(__file__))
		shared_log.logger = shared_log.Logging(filename=args.log_file, foldername=log_path).get_logger()

	# Instantiate the mapper
	mapper = HGNCMapper(force_update=args.update)

	if args.reverse:
		# Perform HGNC-to-Gene mapping
		gene_symbol = mapper.hgnc_to_gene(args.query)
		if gene_symbol:
			shared_log.logger.info(f"Gene symbol for HGNC ID {args.query}: {gene_symbol}")
		else:
			shared_log.logger.info(f"No gene symbol found for HGNC ID {args.query}.")
	else:
		# Perform Gene-to-HGNC mapping (default)
		hgnc_id = mapper.gene_to_hgnc(args.query)
		if hgnc_id:
			shared_log.logger.info(f"HGNC ID for gene symbol {args.query}: {hgnc_id}")
		else:
			shared_log.logger.info(f"No HGNC ID found for gene symbol {args.query}.")


if __name__ == "__main__":
	main()