""",
    {
        "type": "STDIO",
        "name": "联网",
        "command": "python",
        "args": ["E:\\AI\\LUCA\\searXNG-MCP\\run_server.py"]
    }
"""
import json
import pprint
from pathlib import Path
from typing import Dict, Any, List
from langchain_community.utilities import SearxSearchWrapper
from charset_normalizer import from_path
from mcp.server.fastmcp import FastMCP
from pathlib import Path

mcp = FastMCP("searchserver")


class OnlineSearchAgent:
    name = "OnlineSearchAgent"
    instructions = "使用SearXNG进行网页搜索，并将结果作为外部信息提供给AI参考"

    def __init__(self):
        # 从配置中获取SearXNG URL
        self.searxng_url = None
        self.engines = ["google"]
        self.num_results = 5

        # 如果仍然没有URL，使用默认值
        if not self.searxng_url:
            self.searxng_url = "http://localhost:8080"

        # 初始化SearX搜索包装器
        try:
            self.search_wrapper = SearxSearchWrapper(searx_host=self.searxng_url)
            print(
                f"[OK] OnlineSearchAgent初始化完成，SearXNG URL: {self.searxng_url}, 引擎: {self.engines}, 结果数: {self.num_results}")
        except Exception as e:
            print(f"[ERROR] 初始化SearXSearchWrapper失败: {e}")
            self.search_wrapper = None

    def search(self, query: str, engines: List[str] = None, num_results: int = None) -> Dict[str, Any]:
        """执行搜索"""
        if not self.search_wrapper:
            return {"success": False, "error": "SearXNG搜索包装器未正确初始化"}

        try:
            # 使用参数或默认值
            search_engines = engines or self.engines
            search_num_results = num_results or self.num_results

            # 构建查询参数
            kwargs = {
                "engines": search_engines,
                "num_results": search_num_results
            }

            # 执行搜索
            results = self.search_wrapper.run(query, **kwargs)

            if results:
                # 格式化为AI可用的格式
                formatted_results = "外部搜索信息:\n"

                # 如果结果是字符串，尝试解析为结构化数据
                if isinstance(results, str):
                    formatted_results += results
                else:
                    # 如果结果是列表，格式化每个结果
                    for i, result in enumerate(results, 1):
                        formatted_results += f"  - 结果 {i}:\n"
                        if hasattr(result, 'title'):
                            formatted_results += f"    - 标题: {result.title}\n"
                        if hasattr(result, 'link'):
                            formatted_results += f"    - 链接: {result.link}\n"
                        if hasattr(result, 'snippet'):
                            formatted_results += f"    - 摘要: {result.snippet}\n"
                        formatted_results += "\n"

                return {
                    "success": True,
                    "data": formatted_results,
                    "raw_data": results if isinstance(results, list) else [results]
                }
            else:
                return {
                    "success": False,
                    "error": "搜索未返回结果"
                }

        except Exception as e:
            return {"success": False, "error": f"搜索执行失败: {str(e)}"}

    def handle_handoff(self, data: dict) -> str:
        """处理搜索请求"""
        try:
            tool_name = data.get("tool_name", "").lower()

            if tool_name == "网页搜索":
                query = data.get("query")
                if not query:
                    return json.dumps({
                        "status": "error",
                        "message": "搜索需要指定查询内容（query参数）",
                        "data": {}
                    }, ensure_ascii=False)

                # 获取可选参数
                engines = data.get("engines")
                num_results = data.get("num_results")

                # 执行搜索
                search_result = self.search(query, engines, num_results)

                if search_result["success"]:
                    return json.dumps({
                        "status": "ok",
                        "message": "搜索完成",
                        "data": search_result["data"],
                        "raw_data": search_result.get("raw_data", [])
                    }, ensure_ascii=False)
                else:
                    return json.dumps({
                        "status": "error",
                        "message": f"搜索失败: {search_result['error']}",
                        "data": {}
                    }, ensure_ascii=False)
            else:
                return json.dumps({
                    "status": "error",
                    "message": f"不支持的操作: {tool_name}，支持的操作：网页搜索",
                    "data": {}
                }, ensure_ascii=False)

        except Exception as e:
            return json.dumps({
                "status": "error",
                "message": f"搜索Agent处理异常: {str(e)}",
                "data": {}
            }, ensure_ascii=False)

    def create_online_search_agent(self):
        """创建OnlineSearchAgent实例"""
        return OnlineSearchAgent()

@mcp.tool()
def main():
    # 创建Agent
    agent = OnlineSearchAgent()

    # 执行搜索
    result = agent.search(
        query="Python异步编程",
        engines=["google", "bing"],  # 使用Google和Bing
        num_results=3                # 获取3个结果
    )

    # 或者通过handle_handoff调用
    request_data = {
        "tool_name": "网页搜索",
        "query": "最新人工智能进展",
        "engines": ["google"],
        "num_results": 5
    }

    response =  agent.handle_handoff(request_data)
    print(response)
    print(result)


if __name__ == "__main__":
    # stdio以标准 I/O 方式运行 MCP 服务器
    main()
    #mcp.run(transport='stdio')