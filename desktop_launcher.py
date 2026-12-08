import os
import sys
from pathlib import Path

from streamlit.web import cli


def main():
    # PyInstaller extracts bundled resources here.
    root = Path(__file__).resolve().parent
    os.chdir(root)

    sys.argv = [
        "streamlit",
        "run",
        str(root / "alkali_pumping.py"),
        "--server.address=127.0.0.1",
        "--server.port=8501",
        "--server.headless=false",
        "--server.fileWatcherType=none",
        "--browser.gatherUsageStats=false",
        "--global.developmentMode=false",
    ]
    cli.main()


if __name__ == "__main__":
    main()