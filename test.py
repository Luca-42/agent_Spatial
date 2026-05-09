
import json
import httpx
from typing import Any
from mcp.server.fastmcp import FastMCP
from pathlib import Path
import os
import logging
#输出日志
base_dir = Path("./test") #可操作的目录

print("(list_file)")
file_list = []
for item in base_dir.rglob("*"):
    if item.is_file():
        stats = str(item)
        size = str(item.stat().st_size) #path包下的功能
        file = stats + " size:" + size + "字节"
        file_list.append(file)