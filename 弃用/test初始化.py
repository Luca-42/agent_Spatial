from pathlib import Path
import json

#SearXNG加载
import requests
import time
import docker
import subprocess
import os
with open('../user_config.json', 'r', encoding='utf-8') as f:
    config = json.load(f)
def load_SearXNG_docker():
    #加载docker
    #启动docker desktop
    print("正在启动 Docker Desktop...")
    # 方法1：直接启动 Docker Desktop 可执行文件
    docker_paths =Path(config["docker_paths"])
    try:
        subprocess.Popen(docker_paths)
        #等待docker启动，可以换成更智能的判断
        time.sleep(20)
        print(f"✅已启动: {docker_paths}")
    except Exception as e:
        print(f"❌启动失败: {e}")

if __name__ == "__main__":
   load_SearXNG_docker()