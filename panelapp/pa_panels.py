# Copyright (c) 2024-2025 Alberto Pessoa
# MIT License - see LICENSE in this directory.

import os
import argparse
from curl_cffi import requests
from datetime import date
import time
import json
from concurrent.futures import ThreadPoolExecutor, as_completed
from log import shared_log

# Snapshot directory: PANELAPP_DATA_DIR wins, otherwise <repo>/data/panelapp, so
# every runtime artifact lives under the project's single data directory.
_REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUTPUT_DIR = os.getenv('PANELAPP_DATA_DIR', os.path.join(_REPO_ROOT, 'data', 'panelapp'))

class PanelAppDownloader:
	BASE_URL = {
		'UK': 'https://panelapp.genomicsengland.co.uk',
		'AU': 'https://panelapp-aus.org'
	#	'AU': 'https://panelapp.agha.umccr.org'
	}

	sleep_time = 1

	def __init__(self, country=None, force_update=False):
		os.makedirs(OUTPUT_DIR, exist_ok=True)
		self.today = date.today().strftime('%Y-%m-%d')
		if country is None:
			self.output_files = dict()
			for c in self.BASE_URL:
				self.country = c
				self.base_url = self.BASE_URL[c]
				self.today = date.today().strftime('%Y-%m-%d')
				self.output_file = os.path.join(OUTPUT_DIR, f"pa_panels_{c}_{self.today}.json")
				self.output_files[c] = self.output_file
				self.process_panels(force_update=force_update)
		else:
			if country not in self.BASE_URL:
				shared_log.logger.error(f"Invalid country: {country}. Supported countries are: {', '.join(self.BASE_URL.keys())}")
				return
			self.country = country
			self.base_url = self.BASE_URL[country]
			self.output_file = os.path.join(OUTPUT_DIR, f"pa_panels_{self.country}_{self.today}.json")
			self.process_panels(force_update=force_update)

	def _get_panel_ids(self):
		"""
		Retrieve all panel IDs from the PanelApp API for the specified country.
		"""
		page = 1
		processed_ids = []
		url = f"{self.base_url}/api/v1/panels/?format=json"

		while True:
			for attempt in range(10):
				try:
					response = requests.get(url, impersonate="chrome")
					response.raise_for_status()
					content = response.json()
					shared_log.logger.info(f"Downloaded page {url}")
					time.sleep(self.sleep_time)
					break
				except Exception as e:
					wait_time = 30 + 2 ** attempt
					shared_log.logger.warning(f"Attempt {attempt + 1}/10 failed fetching {url}: {e}. Retrying in {wait_time}s.")
					time.sleep(wait_time)
			else:
				shared_log.logger.error(f"Failed to fetch panel IDs from {url} after 10 attempts.")
				return processed_ids

			processed_ids.extend(result['id'] for result in content.get('results', []))
			if not content.get('next'):
				break
			url = content['next']
			page += 1

		return processed_ids

	def _download_panel(self, panel_id):
		"""
		Download the details of a specific panel by its ID.
		"""
		url = f"{self.base_url}/api/v1/panels/{panel_id}/?format=json"

		for attempt in range(10):
			try:
				response = requests.get(url, impersonate="chrome")
				response.raise_for_status()
				time.sleep(self.sleep_time)
				return panel_id, response.json()
			except Exception as e:
				wait_time = 30 + 2 ** attempt
				shared_log.logger.warning(f"Attempt {attempt + 1}/10 failed downloading panel {panel_id}: {e}. Retrying in {wait_time}s.")
				time.sleep(wait_time)

		shared_log.logger.error(f"Failed to download panel ID {panel_id} after 10 attempts.")
		return panel_id, None

	def _download_panels(self, panel_ids):
		"""
		Download details for all specified panels concurrently.
		"""
		output = []
		with ThreadPoolExecutor(max_workers=5) as executor:
			future_to_panel = {executor.submit(self._download_panel, panel_id): panel_id for panel_id in panel_ids}

			for future in as_completed(future_to_panel):
				panel_id = future_to_panel[future]
				try:
					panel_id, data = future.result()
					if data:
						shared_log.logger.info(f"Successfully retrieved data for panel ID {panel_id}")
						output.append(data)
				except Exception as e:
					shared_log.logger.error(f"Failed to process panel ID {panel_id}. Error: {e}")
		
		return output

	def process_panels(self, force_update=False):
		"""
		Retrieve and process all panels, organizing data by panel name.
		"""

		if os.path.exists(self.output_file) and not force_update:
			shared_log.logger.info(f"Latest data already exists locally at {self.output_file}.")
			return

		panel_ids = self._get_panel_ids()

		panel_data = self._download_panels(panel_ids)
		processed_data = {
			'date': self.today,
			'panels': {panel['name']: panel for panel in panel_data if isinstance(panel, dict)}
		}

		with open(self.output_file, 'w') as json_file:
			json.dump(processed_data, json_file, separators=(',', ':'), indent=4)
		shared_log.logger.info(f"Data saved to {self.output_file}")


def main():
	parser = argparse.ArgumentParser(description="Download PanelApp panel data for a specified country.")
	parser.add_argument('--country', choices=['UK', 'AU'], help="PanelApp country (either UK or AU)")
	parser.add_argument("--update", action="store_true", help="Force update of the PanelApp panel data.")
	parser.add_argument("--log_file", type=str, help="Path to a log file (default: log to stdout).")

	args = parser.parse_args()

	if args.log_file:
		log_path = os.path.abspath(os.path.dirname(__file__))
		shared_log.logger = shared_log.Logging(filename=args.log_file, foldername=log_path).get_logger()

	PanelAppDownloader(country=args.country, force_update=args.update)

if __name__ == "__main__":
	main()