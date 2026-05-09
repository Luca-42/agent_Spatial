from mcp.server.fastmcp import FastMCP
from pathlib import Path
import json
import os

with open('user_config.json', 'r', encoding='utf-8') as f:
    config = json.load(f)


mcp = FastMCP("noteserver")
dir = config["note"] #可操作的目录

@mcp.tool()
def read_note(name: str) -> str:
    """阅读笔记
    :param name:笔记名字（带上.json后缀）
    :return:笔记内容
    """
    try:
        #拼接
        note_dir=Path(f"{dir}\\{name}")
        # 1. 读取JSON文件
        with open(note_dir, 'r', encoding='utf-8') as f:
            note = json.load(f)  # data现在是Python字典
        # 2. 返回
        return note
    except Exception as e:
        return f"An error occurred: {e}"

@mcp.tool()
def write_note(name,title,contents: str) :
    """记录笔记，文件不存在则创建
    :param name:笔记文件字（带.json后缀）
    :param title:笔记标题
    :param contents:笔记内容（以中文形式记录）
    """
    #拼接
    try:
        note_dir=Path(f"{dir}\\{name}")
        if os.path.exists(note_dir):
            pass
        else:
            with open(note_dir, 'w', encoding='utf-8') as f:
                json.dump({}, f)
        # 打开
        with open(note_dir, 'r', encoding='utf-8') as f:
            note = json.load(f)  # data现在是Python字典
        # 2. 添加新元素（例如：添加城市信息）
        note[title] = contents
        # 3. 写回JSON文件
        with open(note_dir, 'w', encoding='utf-8') as f:
            json.dump(note, f, indent=4)  # 使用indent让文件有格式化缩进
    except Exception as e:
        return f"An error occurred: {e}"

if __name__ == "__main__":
    # stdio以标准 I/O 方式运行 MCP 服务器
    mcp.run(transport='stdio')