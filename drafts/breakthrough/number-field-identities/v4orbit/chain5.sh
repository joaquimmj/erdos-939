#!/bin/bash
cd /home/user/erdos-939/drafts/breakthrough/number-field-identities/v4orbit
ulimit -v 2500000
TMO=60 MINN=5 timeout 1150 nice -n 19 /home/user/sage-venv/bin/python v4scan.py 5 6 4 1000003 > scan_n5.txt; echo "scan5 rc=$?" >> chain.log
P=1000003 timeout 1150 nice -n 19 /home/user/sage-venv/bin/python v4exact.py < scan_n5.txt > exactp_n5.txt; echo "exact5 rc=$?" >> chain.log
