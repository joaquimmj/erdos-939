#!/bin/bash
# Keeps the K = 6 run going: workers exit at 1.5 GB (Singular leak) and are restarted within 20 s.
until [ -e /home/user/job6.done ]; do /home/user/ensure6.sh >/dev/null 2>&1; sleep 20; done
