
import os
import sys
os.environ["R_HOME"] = 'C:/Users/DELL/Miniconda3/Lib/R/bin'
os.environ["PATH"] = ("C:/Users/DELL/Miniconda3/Lib/R/bin/x64") + ";" + os.environ["PATH"]
import rpy2.robjects as robjects
#mcp = FastMCP("Simple Subprocess Server")



#@mcp.tool
def run_command(command: str) :
    robjects.r.source(command)
    x = robjects.r('x')  # 获取脚本里的变量
    y = robjects.r('y')
    print(x)  # [1] 1 2 3 4
    print(y)  # [1]  1  4  9 16


if __name__ == "__main__":
    run_command("script.R")
    #mcp.run()