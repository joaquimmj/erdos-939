#!/bin/bash
ulimit -v 3000000
for fam in Z6 Z3 Z2 Z2Z2; do
  timeout 7000 nice -n 10 /home/user/sage-venv/bin/python run_m.py $fam 6 >> run_m_all.log 2>&1
done
echo ALLDONE >> run_m_all.log
