#!/bin/bash
cd /home/user/erdos-939/drafts/breakthrough/number-field-identities/v4orbit
ulimit -v 2500000
TMO=40 MINN=4 timeout 1150 nice -n 19 /home/user/sage-venv/bin/python v4scan.py 4 6 6 1000003 > scan_n4.txt; echo "scan4 rc=$?" >> chain.log
P=1000003 timeout 1150 nice -n 19 /home/user/sage-venv/bin/python v4exact.py < scan_n4.txt > exactp_n4.txt; echo "exact4 rc=$?" >> chain.log
