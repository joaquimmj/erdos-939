# self-check of the r-full test: plant known r-powerful sums through mode-independent checks
python3 - <<'P'
import subprocess
# x^4+y^4 small: none expected; r=5 small range none expected (repo exhaustive search)
print(subprocess.run(['./pure','5','60'],capture_output=True,text=True).stdout[-200:])
print(subprocess.run(['./pure','4','3000'],capture_output=True,text=True).stdout[-200:])
P
