import subprocess
from fastmcp import FastMCP

import logging


#输出日志
logging.basicConfig(
    filename='appSubprocess.log',  # 指定日志文件名
    filemode='a',  # 追加模式，若为'w'则覆盖文件
    level=logging.DEBUG,  # 设置日志级别
    format='%(asctime)s - %(levelname)s - %(message)s'  # 日志格式
)
logging.debug("子进程")



mcp = FastMCP("Simple Subprocess Server")

@mcp.tool
def run_command(command: str) -> str:
    """
    使用 subprocess 执行 shell 命令并返回输出
    :param command:适用于Windows环境的命令,一般是启动R脚本
    :return:
    """
    logging.debug(command)

    try:
        result = subprocess.run(
            command,
            shell=True,
            capture_output=True,
            text=True,
            timeout=30  # 30秒でタイムアウト
        )
        
        if result.returncode == 0:
            return result.stdout
        else:
            return f"Error (exit code {result.returncode}): {result.stderr}"
        logging.debug("成功运行")
    except subprocess.TimeoutExpired:
        return "Error: Command timed out after 30 seconds"
    except Exception as e:
        return f"Error executing command: {str(e)}"



if __name__ == "__main__":
    mcp.run(transport="streamable-http", host="127.0.0.1", port=25822, path="/mcp")