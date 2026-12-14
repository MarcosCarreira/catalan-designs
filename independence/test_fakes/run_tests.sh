cd ~/t1test; export TB=$HOME/t1test
L="$TB/toolchain/bin/le""an"
rm -f shutdown_called; FAKE_SLEEP=0 FAKE_LEANFAIL=Pre.lean timeout 60 bash t1.sh > run3.txt 2>&1; echo "test3 exit $?"; grep -E 'preflight|===' run3.txt | head -5; cat shutdown_called
sed -e 's/^PROC_CAP_GB=235/PROC_CAP_GB=0/' t1.sh > t1cap.sh
rm -f shutdown_called; FAKE_SLEEP=5 FAKE_FAIL=Deep.Frob.Model timeout 100 bash t1cap.sh > run4.txt 2>&1; echo "test4 exit $?"; grep -E 'KILLED|1\.0[12] |\.\. |stopped' run4.txt | head -8
rm -f shutdown_called; FAKE_SLEEP=0 timeout 100 bash t1.sh > run5.txt 2>&1; echo "test5 exit $?"; sed -n '/CatalanExponent.lean (md5/,$p' home/RESULT.txt | head -12
mv toolchain/bin/leanchecker toolchain/bin/lc.off; rm -f shutdown_called; FAKE_SLEEP=0 timeout 100 bash t1.sh > run6.txt 2>&1; echo "test6 exit $?"; grep -E 'leanchecker' home/RESULT.txt; mv toolchain/bin/lc.off toolchain/bin/leanchecker
( exec -a "$L ./X.lean" sleep 6 ) & sleep 0.5; timeout 20 bash t1.sh > run7.txt 2>&1; echo "test7 exit $?"; grep -m2 STOP run7.txt; wait
