#加一个确认功能比较好吧
import subprocess
import json
import sys
from mcp.server.fastmcp import FastMCP
from pathlib import Path
import pexpect


with open('user_config.json', 'r', encoding='utf-8') as f:
    config = json.load(f)

mcp = FastMCP("powershellserver")


#@mcp.tool()
def execute_powershell(command_script,time_out):
    """
    执行PowerShell命令或脚本。
    :param command_script: 要执行的PowerShell命令字符串。
    :param time_out:设置超时时间，根据命令灵活决定
    :return: 命令执行结果（成功时为标准输出，失败时为错误信息）。
        """
    try:
        # 使用powershell.exe执行命令，捕获输出和错误
        result = subprocess.run(
            ['powershell.exe', '-Command', command_script],
            capture_output=True,
            text=True,
            check=True,  # 如果命令返回非零退出码，抛出异常
            timeout = time_out,  # 设置超时时间，防止长时间挂起
            input = "y\n"
        )
        try:
            print(result)
        except:
            print("无法打印result")
        return result.stdout.strip()
    except subprocess.CalledProcessError as e:
        # 命令执行失败，返回标准错误
        return f"PowerShell执行错误: {e.stderr}"


def execute_powershell2(R_script):
    import subprocess
    # 将两个命令组合在一个 PowerShell 会话中
    powershell_cmd = r"""
    conda activate r_env
    Rscript script.R
    """
    # 使用 -Command 参数执行多行命令
    p = subprocess.Popen(["powershell.exe", "-Command", powershell_cmd],
                         stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                         text=True, encoding='utf-8')

    # 获取实时输出
    for line in iter(p.stdout.readline, ''):
        print(line.strip())

    p.wait()




if __name__ == "__main__":   #只有作为主文件时才成立，所以后面的内容在被调用时候不会运行
    #result=execute_powershell("conda create -n r_env r-base -c conda-forge",30)
    result2=execute_powershell2("1")
    print(result2)


    #mcp.run(transport='stdio')