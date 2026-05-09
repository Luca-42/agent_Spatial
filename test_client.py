import asyncio
from fastmcp import Client
from pathlib import Path
import sys
import subprocess

serverpath = Path("Rcmd_server.py")
subprocess.Popen([
    sys.executable,  # 当前虚拟环境的Python解释器
    str(serverpath)  # MCP服务脚本路径
],
stdout=subprocess.DEVNULL,  # 丢弃标准输出（横幅、INFO日志等）
stderr=subprocess.DEVNULL,  # 丢弃标准错误（ERROR端口占用等信息）
)
async def main():
    # サーバーファイルに接続
    config = {
        "mcpServers": {
            "local-mcp-server": {
                "url": "http://127.0.0.1:25822/mcp",
                "transport": "streamable-http"
            }
        }
    }

    #client = Client("Rcmd_server.py")
    client = Client(config)

    async with client:
        # 利用可能なツールを表示
        tools = await client.list_tools()
        print("Available tools:")
        for tool in tools:
            print(f"- {tool.name}: {tool.description}")
        
        print("\n" + "="*50)
        
        # テストコマンド実行
        test_commands = ["Rscript script.R"]
        
        for cmd in test_commands:
            print(f"\nExecuting: {cmd}")
            print("-" * 30)
            result = await client.call_tool("run_command", {"command": cmd})
            print(result.content[0].text)

if __name__ == "__main__":
    asyncio.run(main())