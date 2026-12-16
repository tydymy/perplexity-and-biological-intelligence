#!/bin/bash
# run a script that reads newly downloaded files in Python isolated mode (-I): no user site, no cwd on sys.path
cd "$(dirname "$0")"; S=$1; shift
exec "${PYTHON:-python3}" -I -c "import sys; sys.path.insert(0,'$(pwd)'); sys.argv=['$S']+sys.argv[1:]; exec(compile(open('$S').read(),'$S','exec'))" "$@"
