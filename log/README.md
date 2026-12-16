# log

Simple Python module for consistent logging across multiple modules.

## shared_log

`shared_log` is a Python utility that configures a logger for console and/or file output, providing a shared logger instance across modules without duplicating configuration code.

### Features
- **Global logger instance** — Access the same logger from any module in your application.
- **Console and file output** — Log to console by default; optionally write to files with automatic folder creation.
- **Rich formatting** — Log messages include timestamps, log level, module name, and message.
- **Multiple log levels** — Supports `DEBUG`, `INFO`, `WARNING`, `ERROR`, and `CRITICAL`.
- **Flexible configuration** — Easy to customize basename, folder, console output, and log level.
- **Command lifecycle logging** — Built-in functions (`log_header()` and `log_footer()`) to log startup/completion with metadata and duration.
- **Easy integration** — Works seamlessly with scripts, classes, and `argparse`.

### Installation

No external dependencies — only uses the Python standard library.

---

### Usage

#### 1. Basic Logging to Console

```python
from log import shared_log

shared_log.logger.info("This will log to console only.")
```

---

#### 2. Logging to a File

```python
from log import shared_log

shared_log.logger = shared_log.Logging(basename='mylog', foldername='logs', log_level='DEBUG').get_logger()
shared_log.logger.debug("This will be logged to logs/mylog_YYYY-MM-DD.log")
```

---

#### 3. Shared Logger Across Modules

**module_a.py**:
```python
from log import shared_log

def function_a():
    shared_log.logger.info("Logging from module A")
```

**module_b.py**:
```python
from log import shared_log

def function_b():
    shared_log.logger.warning("Logging from module B")
```

**main.py**:
```python
from log import shared_log
import module_a, module_b

# Update shared logger to log to a file and at DEBUG level
shared_log.logger = shared_log.Logging(basename='application', foldername='logs', log_level='DEBUG').get_logger()

def main():
    shared_log.logger.debug("Starting main script")
    module_a.function_a()
    module_b.function_b()

if __name__ == "__main__":
    main()
```

---

#### 4. Using `argparse` for Standalone or Module Execution

**example_script.py**:
```python
import argparse
from log import shared_log

def function():
    shared_log.logger.warning("Logging from function")

def main():
    parser = argparse.ArgumentParser(description="Example script with logging support.")
    parser.add_argument(
        "--log_name",
        type=str,
        help="Base name of the log file (default: log to stdout)."
    )
    args = parser.parse_args()

    if args.log_name:
        shared_log.logger = shared_log.Logging(basename=args.log_name, foldername="logs").get_logger()

    shared_log.logger.info("Running the main function.")
    function()

if __name__ == "__main__":
    main()
```

---

#### 5. Using `argparse` for Standalone or Module Execution with a class-based approach

**example_script.py**:
```python
import argparse
from log import shared_log

class ExampleClass:
    def function(self):
        shared_log.logger.info("ExampleClass: Logging from function...")

    def another_function(self):
        shared_log.logger.warning("ExampleClass: Logging from another function...")

    def run_all(self):
        shared_log.logger.info("ExampleClass: Running all functions.")
        self.function()
        self.another_function()

def main():
    parser = argparse.ArgumentParser(description="Example script using a class with logging support.")
    parser.add_argument(
        "--log_name",
        type=str,
        help="Base name of the log file (default: log to stdout)."
    )
    args = parser.parse_args()

    if args.log_name:
        shared_log.logger = shared_log.Logging(basename=args.log_name, foldername="logs").get_logger()

    shared_log.logger.info("Running the main function.")
    example = ExampleClass()
    example.run_all()

if __name__ == "__main__":
    main()
```

##### Example Commands:

- Run and log to console:
  ```bash
  python example_script.py
  ```

- Run and log to file:
  ```bash
  python example_script.py --log_name=my_script_log
  ```

#### 6. Using `log_header()` and `log_footer()` for Command Lifecycle Logging

Track command startup and completion with metadata and automatic duration calculation:

**example_script.py**:

```python
from log import shared_log

def main():
    # Initialize logger
    shared_log.logger = shared_log.Logging(
        basename='my_command',
        foldername='logs'
    ).get_logger()
    
    # Log startup with metadata
    start_time = shared_log.log_header({
        "assay_id": "ASSAY_001",
        "working_dir": "/data/analysis",
        "mode": "production"
    })
    
    try:
        # Your processing code here
        shared_log.logger.info("Processing data...")
        # ... do work ...
        
        # Log successful completion
        shared_log.log_footer(start_time, success=True)
    except Exception as e:
        # Log failure with error message
        shared_log.log_footer(start_time, success=False, error_message=str(e))
        raise

if __name__ == "__main__":
    main()
```

**Output example**:

```
2025-01-06 10:30:45 — INFO — example_script — ============================================================
2025-01-06 10:30:45 — INFO — example_script — assay_id: ASSAY_001
2025-01-06 10:30:45 — INFO — example_script — mode: production
2025-01-06 10:30:45 — INFO — example_script — Start Time: 2025-01-06 10:30:45
2025-01-06 10:30:45 — INFO — example_script — working_dir: /data/analysis
2025-01-06 10:30:45 — INFO — example_script — ============================================================
2025-01-06 10:30:45 — INFO — example_script — Processing data...
2025-01-06 10:30:47 — INFO — example_script — ============================================================
2025-01-06 10:30:47 — INFO — example_script — Command completed successfully
2025-01-06 10:30:47 — INFO — example_script — Duration: 0:00:02.123456
2025-01-06 10:30:47 — INFO — example_script — End Time: 2025-01-06 10:30:47
2025-01-06 10:30:47 — INFO — example_script — ============================================================
```

---

#### 7. Using `--verbose` Flag for Debug Logging

You can enhance your script to support a `--verbose` flag, enabling more detailed (DEBUG-level) logging when needed:

**example_script.py**:

```python
import argparse
from log import shared_log

def main():
    parser = argparse.ArgumentParser(description="Example script with verbose logging.")
    parser.add_argument(
        "--log_name",
        type=str,
        help="Base name of the log file (default: log to stdout)."
    )
    parser.add_argument(
        "-v", "--verbose",
        action="store_true",
        help="Enable verbose (DEBUG-level) logging"
    )
    args = parser.parse_args()

    log_level = "DEBUG" if args.verbose else "INFO"

    if args.log_name:
        shared_log.logger = shared_log.Logging(
            basename=args.log_name,
            foldername="logs",
            log_level=log_level
        ).get_logger()
    else:
        # Ensure console logging with appropriate level if no log file specified
        shared_log.logger.setLevel(
            getattr(shared_log.logging, log_level)
        )

    shared_log.logger.info("Running with log level: %s", log_level)
    shared_log.logger.debug("This debug message will only appear if --verbose is used")

if __name__ == "__main__":
    main()
```

##### Example Commands:

* Run with default log level (`INFO`):

  ```bash
  python example_script.py
  ```

* Run with verbose logging:

  ```bash
  python example_script.py --verbose
  ```

* Run with file logging and verbose logging:

  ```bash
  python example_script.py --log_name=debug_log --verbose
  ```

---

## License
This project is licensed under the MIT License.