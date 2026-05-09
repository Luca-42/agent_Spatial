#自动的环境配置流程，配置环境的时候先选择这个工具，不行的再自行解决

#加一个确认功能比较好吧
import subprocess
import json
import sys
from mcp.server.fastmcp import FastMCP
from pathlib import Path
import pexpect


with open('user_config.json', 'r', encoding='utf-8') as f:
    config = json.load(f)

mcp = FastMCP("envserver")


#@mcp.tool()
def env_build_simple(env,pickage):
    """
    启动简单的环境安装程序，配置环境时先使用这个工具，没安装上的那些再去用powershell解决
    :param env: 要配置的环境
    :param pickage:要向其中安装的包（多个包，用x隔开）
    :return: 是否安装成功
        """
    try:
        # 使用powershell.exe执行命令，捕获输出和错误
        result = subprocess.run(
            ['powershell.exe', '-Command', "自动尝试安装包.sh"],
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