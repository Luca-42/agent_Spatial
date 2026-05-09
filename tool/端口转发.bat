@echo off
echo done
::每个电脑都能用
ssh -N -f -L localhost:18888:192.2.6.15:18888 -p 22 kywgroup01@10.3.244.104

