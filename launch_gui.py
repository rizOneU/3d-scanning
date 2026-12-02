"""Double-click launcher: select input, adjust two cuts, export to a new folder."""
from datetime import datetime
from pathlib import Path
import sys

from leg_shell import main

if __name__ == '__main__':
    destination = Path(__file__).resolve().parent / 'results' / datetime.now().strftime('%Y%m%d_%H%M%S')
    argv = ['--interactive', '--output', str(destination)]
    if len(sys.argv) > 1:
        argv.insert(0, sys.argv[1])
    try:
        main(argv)
    except Exception as error:
        print(f'Could not finish: {error}')
        input('Press Enter to close...')
        sys.exit(1)
