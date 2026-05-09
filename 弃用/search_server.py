from langchain_community.utilities import SearxSearchWrapper
from mcp.server.fastmcp import FastMCP

mcp = FastMCP("searchserver")


@mcp.tool()
def SearXNG_search(search):
    """
    进行网络搜索
    :param search: 搜索关键词
    :return: 搜索结果
    """
    #这里不能写"http://localhost:8085"！！！！！！！！！！！！！！
    search_wrapper = SearxSearchWrapper(searx_host="http://127.0.0.1:8085")
    result = search_wrapper.run(search)
    return(result)




if __name__ == "__main__":
    # stdio以标准 I/O 方式运行 MCP 服务器
    mcp.run(transport='stdio')