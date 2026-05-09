import json
import httpx
from typing import Any
from mcp.server.fastmcp import FastMCP
from pathlib import Path
import os
import logging
#输出日志
logging.basicConfig(
    filename='appfile.log',  # 指定日志文件名
    filemode='a',  # 追加模式，若为'w'则覆盖文件
    level=logging.DEBUG,  # 设置日志级别
    format='%(asctime)s - %(levelname)s - %(message)s'  # 日志格式
)
logging.debug("文件")
mcp = FastMCP("fileserver")
base_dir = Path("./test") #可操作的目录

@mcp.tool()
#解决文件过大与编码方式问题：https://chat.deepseek.com/a/chat/s/10ce8a38-3af6-4281-b31e-228c7c24941d
def read_file(name: str) -> str:
    """查看E:\AI\LUCA\test下的文件，不宜读取250000字节以上的文件
    :param name: 文件名字
    :return:文件内容.
    """
    logging.debug(name)
    logging.debug("read_file")

    try:
        with open(base_dir / name, "r") as f:
            content = f.read()
        return content
    except Exception as e:
        return f"An error occurred: {e}"

@mcp.tool()
def write_file(name: str,content:str) -> str:
    """
    写文件，一般是r脚本，路径锁定在在E:\AI\LUCA\test下
    :param name:脚本名字
    :param content:脚本内容
    :return:是否成功
    """
    logging.debug(name)
    logging.debug("write_file")

    try:
        with open(base_dir / name, "r") as f:
            f.write = content
        return "成功"
    except Exception as e:
        return f"An error occurred: {e}"

@mcp.tool()
def list_files() -> list[str]:
    """
    返回E:\AI\LUCA\test下的文件列表
    :return: 文件列表和文件大小
    """

    print("(list_file)")
    file_list = []
    for item in base_dir.rglob("*"):
        if item.is_file():
            stats = str(item)
            size = str(item.stat().st_size)  # path包下的功能
            file = stats + " size:" + size + "字节"
            file_list.append(file)
    logging.debug(file_list)
    logging.debug("file_list")
    return file_list

@mcp.tool()
def rename_file(name: str, new_name: str) -> str:
    """重命名或移动E:\AI\LUCA\test下的文件
    :param name:原始文件路径（相对于 base_dir）
    :param new_name:新文件路径（相对于 base_dir）
    :return:操作结果信息字符串
    """
    logging.debug(name)
    logging.debug("rename_file")
    print(f"(rename_file {name} -> {new_name})")
    try:
        new_path = base_dir / new_name
        if not str(new_path).startswith(str(base_dir)):
            return "Error: new_name is outside base_dir."

        os.makedirs(new_path.parent, exist_ok=True)
        os.rename(base_dir / name, new_path)
        return f"File '{name}' successfully renamed to '{new_name}'."
    except Exception as e:
        return f"An error occurred: {e}"

if __name__ == "__main__":
    # stdio以标准 I/O 方式运行 MCP 服务器
    mcp.run(transport='stdio')