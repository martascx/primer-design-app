# Copyright (c) 2025-2026 Alberto Pessoa
# MIT License - see LICENSE in this directory.

import logging
import os
from datetime import datetime
from pathlib import Path

logger = None

class Logging:
    """
    Logging handler for unified logging across multiple modules.

    Notes:
    - A log file is only created if a `foldername` is stated.
    - If `foldername` is None, `console` must be True.
    - Automatically adds module name and timestamp to each log line.
    
    Args:
        basename (str, optional): Base name for the log file. Defaults to 'log'.
        foldername (str, optional): Folder to store logs. Defaults to None.
        console (bool, optional): Whether to log to console. Defaults to True.
        log_level (str, optional): Logging level (e.g., 'DEBUG', 'INFO', 'WARNING'). Defaults to 'INFO'.
        logger_key (str, optional): Unique key to identify the logger instance. 
            Defaults to a combination of basename and foldername, or 'console_only' if no folder is provided.
    """

    def __init__(self, basename='log', foldername=None, console=True, log_level='INFO', logger_key=None):
        global logger
        self.basename = Path(basename).stem
        self.foldername = foldername
        self.console = console
        self.log_level = log_level.upper()
        self.logger_key = logger_key

        if self.foldername:
            Path(self.foldername).mkdir(parents=True, exist_ok=True)

        if not self.logger_key:
            self.logger_key = "console_only" if self.foldername is None else f"{self.basename}|{self.foldername}"

        logger = logging.getLogger(self.logger_key)
        
        logger.setLevel(getattr(logging, self.log_level, logging.INFO))
        logger.propagate = False

        formatter = logging.Formatter(
            "%(asctime)s — %(levelname)s — %(module)s — %(message)s",
            datefmt="%Y-%m-%d %H:%M:%S"
        )
        if not self.console and not self.foldername:
            raise Exception("foldername can't be None if console output is set to False")
        
        if self.console:
            console_handler = logging.StreamHandler()
            console_handler.setFormatter(formatter)
            logger.addHandler(console_handler)

        if self.foldername:
            log_basename = f'{self.basename}_{datetime.now().strftime("%Y-%m-%d")}.log'
            log_path = Path(self.foldername) / log_basename
            file_handler = logging.FileHandler(log_path)
            file_handler.setFormatter(formatter)
            logger.addHandler(file_handler)

    def get_logger(self, log_level=None):
        """Returns the configured logger instance."""
        if log_level:
            logger.setLevel(getattr(logging, log_level.upper(), logging.INFO))
        return logger

def log_header(metadata: dict = dict()) -> datetime:
    """
    Log command startup information.
    
    Args:
        metadata (dict, optional): Additional metadata to log (e.g., assay_id, working_dir, etc.)
    
    Returns:
        datetime: Timestamp of command start for use in log_command_completion()
    """

    if logger is None:
        raise Exception("Logger not initialized. Please initialize Logging before using this function.")

    start_time = datetime.now()

    if "Start Time" in metadata:
        raise ValueError("Metadata key 'Start Time' is reserved and cannot be used.")
    
    logger.info("=" * 60)
    metadata["Start Time"] = start_time.strftime("%Y-%m-%d %H:%M:%S")
    
    for key in sorted(metadata.keys()):
        value = metadata[key]
        if value is not None:
            logger.info("%s: %s", key, value)
    
    logger.info("=" * 60)
    
    return start_time


def log_footer(start_time: datetime, success: bool = True, error_message = None) -> None:
    """
    Log command completion with duration information.
    
    Args:
        start_time (datetime): Timestamp from log_command_start()
        success (bool, optional): Whether command completed successfully. Defaults to True.
        error_message (str, optional): Error message if command failed. Defaults to None.
    """

    if logger is None:
        raise Exception("Logger not initialized. Please initialize Logging before using this function.")

    end_time = datetime.now()
    duration = end_time - start_time

    logger.info("=" * 60)
    if success:
        logger.info("Command completed successfully")
    else:
        logger.error("Command failed with error: %s", error_message)
    logger.info("Duration: %s", duration)
    logger.info("End Time: %s", end_time.strftime("%Y-%m-%d %H:%M:%S"))
    logger.info("=" * 60)

if logger is None:
    # Default output: <repo>/data/logs, so every runtime artifact lives under the
    # project's single data directory. PRIMER_LOG_DIR overrides the location;
    # pass console=True/foldername=None to Logging() for console-only use.
    _default_log_dir = os.environ.get(
        'PRIMER_LOG_DIR',
        os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'data', 'logs'),
    )
    logger = Logging(foldername=_default_log_dir).get_logger()