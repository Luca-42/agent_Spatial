"""{
    "type": "STDIO",
    "name": "powershellserver",
    "command": "python",
    "args": ["E:\\AI\\LUCA\\powershell_server.py"]
},"""
#加一个确认功能比较好吧
import subprocess
import json
import sys
from mcp.server.fastmcp import FastMCP
from pathlib import Path

with open('user_config.json', 'r', encoding='utf-8') as f:
    config = json.load(f)

mcp = FastMCP("powershellserver")


@mcp.tool()
def execute_powershell(command_script):
    """
    非交互式执行PowerShell命令。
    :param command_script: 要执行的PowerShell命令字符串。
    :return: 命令执行结果（成功时为标准输出，失败时为错误信息）。
        """
    try:
        # 使用powershell.exe执行命令，捕获输出和错误
        result = subprocess.run(
            ['powershell.exe', '-Command', command_script],
            capture_output=True,
            text=True,
            check=True,  # 如果命令返回非零退出码，抛出异常
            timeout = 30  # 设置超时时间，防止长时间挂起
        )
        return result.stdout.strip()
    except subprocess.CalledProcessError as e:
        # 命令执行失败，返回标准错误
        return f"PowerShell执行错误: {e.stderr}"

@mcp.tool()
def R_command(powershell_cmd:str):
    """
    交互式执行PowerShell命令。
    :param command_script: 要执行的PowerShell命令字符串。
    :return: 命令执行结果（成功时为标准输出，失败时为错误信息）。
        """
    # 使用 -Command 参数执行多行命令
    cmd = ["powershell.exe", "-Command", powershell_cmd]
    p = subprocess.Popen(cmd,
                         stdout=subprocess.PIPE,
                         stderr=subprocess.PIPE,
                         text=True,
                         encoding='utf-8'
                         )
    # 获取实时输出
    for line in iter(p.stdout.readline, ''):
        print(line.strip())
        e=line.strip()
    p.wait()
    return e


if __name__ == "__main__":   #只有作为主文件时才成立，所以后面的内容在被调用时候不会运行
    #execute_powershell()
    mcp.run(transport='stdio')