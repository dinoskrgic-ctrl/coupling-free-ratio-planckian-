#!/bin/bash
cd "$(dirname "$0")"
tr '\n' '\0' < files.txt | xargs -0 -P 4 -I{} sh -c 'python3 -I q_point.py "{}" out >> out/log.txt 2>&1'
echo DONE >> out/log.txt
