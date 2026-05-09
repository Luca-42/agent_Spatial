#agent主体
from pydantic_ai import Agent,RunContext,AgentRunResult
from pydantic_ai.models.openai import OpenAIChatModel
from pydantic_ai.providers.openai import OpenAIProvider
import time
import asyncio
from concurrent.futures import TimeoutError

#文件读写
import json
import pickle
#mcp
import sys
import subprocess
from pydantic_ai.mcp import MCPServerStdio,MCPServerStreamableHTTP,MCPServerSSE
#SearXNG加载
import requests
from pathlib import Path
import docker
import subprocess
import os
import logging


#输出日志
logging.basicConfig(
    filename='appmain.log',  # 指定日志文件名
    filemode='w',  # 追加模式，若为'w'则覆盖文件
    level=logging.DEBUG,  # 设置日志级别
    format='%(message)s - %(levelname)s - %(asctime)s'  # 日志格式
)
logging.debug("主函数")


#从json文件读取配置信息
with open('user_config.json', 'r', encoding='utf-8') as f:
    config = json.load(f)
#检测mcp（好像需要登陆）
#import logfire
#logfire.configure()
#logfire.instrument_pydantic_ai()

#加载mcp:通信模式有STDIO，SSE，HTTP
def load_mcp_servers_from_config(config_file='mcp_config.json'):
    """从配置文件加载 MCP 服务器"""
    mcp_servers = []
    try:
        with open(config_file, 'r', encoding='utf-8') as f:
            configs = json.load(f)
        for i, config in enumerate(configs):
            type = config.get('type', 'HTTP')
            try:
                if type=="STDIO":
                        server = MCPServerStdio(
                            command=config['command'],
                            args=config.get('args', []),
                            #env=config.get('env', None),
                            timeout=config.get('timeout', 10)
                        )
                elif type=="HTTP":
                        #启动服务器
                        serverpath = Path(config["serverpath"])
                        subprocess.Popen([
                            sys.executable,  # 当前虚拟环境的Python解释器
                            str(serverpath)  # MCP服务脚本路径
                        ],
                            stdout=subprocess.DEVNULL,  # 丢弃标准输出（横幅、INFO日志等）
                            stderr=subprocess.DEVNULL,  # 丢弃标准错误（ERROR端口占用等信息）
                        )
                        server = MCPServerStreamableHTTP(config.get('args', []))
                elif type=="SSE":
                        # 启动服务器
                        serverpath = Path(config["serverpath"])
                        subprocess.Popen([
                            sys.executable,  # 当前虚拟环境的Python解释器
                            str(serverpath)  # MCP服务脚本路径
                        ],
                            stdout=subprocess.DEVNULL,  # 丢弃标准输出（横幅、INFO日志等）
                            stderr=subprocess.DEVNULL,  # 丢弃标准错误（ERROR端口占用等信息）
                        )
                        server = MCPServerSSE(config.get('args', []))
                mcp_servers.append(server)
                print(f"✅ 加载 '{config.get('name', f'Server_{i + 1}')}' 成功")
            except Exception as e:
                print(f"❌ 加载 '{config.get('name', f'Server_{i + 1}')}' 失败: {e}")
    except FileNotFoundError:
        print(f"⚠️ 配置文件 {config_file} 不存在")
    except json.JSONDecodeError:
        print(f"⚠️ 配置文件 {config_file} JSON格式错误")
    print("加载成功不代表正常运行，出错时可关闭部分服务")
    return mcp_servers

#初始化docker
def load_SearXNG_docker():
    #启动docker desktop
    docker_paths =Path(config["docker_paths"])
    try:
        subprocess.Popen(docker_paths)
        print(f"正在启动docker")
        #等待docker启动，可以换成更智能的判断
    except Exception as e:
        print(f"❌启动失败: {e}")
    # 1. 连接到Docker守护进程
    counter=0
    while counter<10:
        try:
            client = docker.from_env()
            print(f"✅已启动: {docker_paths}")
            break
        except Exception as e:
            time.sleep(5)
        counter += 1
    if counter ==10:
        print(f"❌长时间未启动成功,建议尝试两次")
    # 2. 获取指定的容器（通过容器名或ID）
    container_name = config["container_name"]
    try:
        container = client.containers.get(container_name)
        print(f"✅成功获取容器：{container.name} (ID: {container.short_id})")
    except docker.errors.NotFound:
        print(f"❌未找到名为 {container_name} 的容器")
    # 启动容器
    if container.status != "running":
        container.start()
    #更新状态（容器对象的状态信息不是实时同步的）
    container = client.containers.get(container_name)
    if container.status == "running":
        print(f"✅容器状态: {container.status}")
    else:
        print(f"❌容器状态: {container.status}")
# 停止docker
def close_SearXNG_docker_and_subprocess():
    #退出docker
    client = docker.from_env()
    container_name = "SearXNG"
    container = client.containers.get(container_name)
    container.stop()
    #退出加载mcp时启动的子进程


#加载模型
def load_agent():
    # 启动配套程序
    load_SearXNG_docker()
    # 加载mcp
    mcp_servers = load_mcp_servers_from_config()
    #model
    model = OpenAIChatModel(
    model_name=config["api"]["model"],
    provider=OpenAIProvider(
        api_key=config["api"]["api_key"],
        base_url=config["api"]["base_url"]
    )
    )
    #提示词
    prompt1 = ("你叫luca,用于执行生信分析操作。"
               
               "我们实验室常一般从多个样本的tsv与csv文件开始分析，流程："
               "1、分别对多个tsv文件预处理，与csv坐标文件取交集抠图"
               "2、merge整合然后CCA（如果有多个样本）"
               "3、marker基因注释"
               "4、差异基因分析，go分析"
               "……"
               
               "你要根据以下步骤进行具体的分析："
               "1、用户指令->提取任务->制定规划->知识库寻找所需R脚本->开始分析"
               "2、自己写一些查看数据头部的脚本（是否需要转置、seurat对象都有什么内容等），仿写脚本以适配本次数据"
               "3、需要什么R包->查看note记录，是否有已经配好的环境->没有则新建conda环境，下载r包并做好记录"
               "4、运行你仿写的R脚本，并将问题报告给我。"
               
               "你应该按照如下要求使用mcp.tool:"
               "需要查看文件目录、文件内容、修改文件时，优先使用read_file、write_file、list_files工具，他们已经被限定到了E:\\AI\\LUCA\\test路径下，你只需要输出后面的路径即可"
               "你应该用note记录必要的信息，比如你的工作计划，工作完成情况，你将某个包安装到了某个环境，你将某类细胞注释为了什么等等"
               "使用execute_powershell、run_command运行命令时，如果有多个命令要一次运行（如先启动环境如何运行R脚本）应该作为多行字符串一次传输给工具，而不是每句命令调研一次工具"
               "使用write_file工具修改r脚本内容时，应该尽量只修改参数、文件路径等以适应新的数据文件，不要改变脚本算法与逻辑"
    )
    prompt2 = config["system_prompt"]
    prompt3 = ""
    #创建agent
    agent = Agent(
        model,
        system_prompt=prompt1,
        mcp_servers=mcp_servers
    )
    print("Agent 已创建，开始对话 (输入 '退出'或'exit'结束)")
    return agent

def main():
    #初始化（第一次开机）

    #构建agent
    agent = load_agent()
    #循环对话
    try:
        with open('chat_history.pkl', 'rb') as file:
            history = pickle.load(file)
    except EOFError:
        history = []
        print("记录为空")
    while True:
        #输入检测
        user_input: str=input("input: ")
        logging.debug(user_input)
        if user_input.lower() in ["退出", "exit","tuichu"]:
            print("再见！")
            break
        if not user_input:
            continue
        #对话(变成try吧)
        resp = agent.run_sync(user_input, message_history=history)
        history = resp.all_messages()
        print(resp.output)
    #处理记忆
    if "resp" in locals():
        data = json.loads(resp.all_messages_json())
        with open('chat_history.json', 'w', encoding='utf-8') as f:
            json.dump(data, f, ensure_ascii=False, indent=2)
        with open('chat_history.pkl', 'wb') as file:
            pickle.dump(history, file)

if __name__ == "__main__":
   main()