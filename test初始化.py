#初始化脚本
#检查环境管理软件

#下载环境管理软件、r语言
#agent主体
from pydantic_ai import Agent,RunContext,AgentRunResult
from pydantic_ai.models.openai import OpenAIChatModel
from pydantic_ai.providers.openai import OpenAIProvider
import time
#文件读写
import json
import pickle
#mcp
from pydantic_ai.mcp import MCPServerStdio,MCPServerStreamableHTTP,MCPServerSSE
#SearXNG加载
import requests
from pathlib import Path
import docker
import subprocess
import os
#从json文件读取配置信息
with open('user_config.json', 'r', encoding='utf-8') as f:
    config = json.load(f)

#检测docker，conda，uv，pip……
#安装conda，接受conda服务：conda tos accept





if __name__ == "__main__":
    load_SearXNG_docker()