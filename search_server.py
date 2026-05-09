#抄了searXNG-MCP项目
#!/usr/bin/env python3
"""
SearXNG MCP 服务器

使用fastmcp框架提供SearXNG搜索功能的MCP服务器。
专注于提供高质量的网页搜索功能。
"""

import asyncio
import json
from typing import Optional, List, Dict, Any, Literal
from urllib.parse import urlencode, urljoin
import os

import httpx
from fastmcp import FastMCP, Context
from pydantic import BaseModel, Field
from enum import Enum

import logging


#输出日志
logging.basicConfig(
    filename='appSearch.log',  # 指定日志文件名
    filemode='a',  # 追加模式，若为'w'则覆盖文件
    level=logging.DEBUG,  # 设置日志级别
    format='%(asctime)s - %(levelname)s - %(message)s'  # 日志格式
)
logging.debug("搜索")



with open('user_config.json', 'r', encoding='utf-8') as f:
    configs = json.load(f)

class SearchResult(BaseModel):
    """搜索结果项"""
    title: str
    url: str
    content: str = ""
    engine: str = ""
    category: str = ""


class SearchResponse(BaseModel):
    """搜索响应"""
    query: str
    number_of_results: int
    results: List[SearchResult]
    suggestions: List[str] = []
    infoboxes: List[Dict[str, Any]] = []


class SearXNGConfig(BaseModel):
    """SearXNG配置，优先从环境变量读取"""
    instance_url: str = Field(default_factory=lambda: configs.get("SEARXNG_INSTANCE", "https://searx.be"),
                              description="SearXNG实例URL")
    timeout: int = Field(default_factory=lambda: int(configs.get("SEARXNG_TIMEOUT", 30)), description="请求超时时间（秒）")
    max_results: int = Field(default_factory=lambda: int(configs.get("SEARXNG_MAX_RESULTS", 20)),
                             description="最大结果数量")
    default_categories: str = Field(default_factory=lambda: configs.get("SEARXNG_DEFAULT_CATEGORIES", "general"),
                                    description="默认搜索分类")
    default_language: str = Field(default_factory=lambda: configs.get("SEARXNG_DEFAULT_LANGUAGE", "all"),
                                  description="默认语言")


# 创建MCP服务器
mcp = FastMCP("SearXNG Search Server")

# 全局配置
config = SearXNGConfig()


async def make_searxng_request(
        endpoint: str,
        params: Dict[str, Any],
        ctx: Optional[Context] = None
) -> Dict[str, Any]:
    """向SearXNG发送请求"""
    url = urljoin(config.instance_url, endpoint)

    if ctx:
        await ctx.info(f"正在请求SearXNG: {url}")

    try:
        async with httpx.AsyncClient(timeout=config.timeout) as client:
            response = await client.get(url, params=params)
            response.raise_for_status()
            return response.json()
    except httpx.TimeoutException:
        raise Exception(f"请求超时: {url}")
    except httpx.HTTPStatusError as e:
        raise Exception(f"HTTP错误 {e.response.status_code}: {e.response.text}")
    except json.JSONDecodeError:
        raise Exception("响应格式错误，无法解析JSON")
    except Exception as e:
        raise Exception(f"请求失败: {str(e)}")


# 真正的实现
async def search_web_impl(
        query: str,
        categories: str = "general",
        engines: Optional[str] = None,
        language: str = "all",
        pageno: int = 1,
        time_range: Optional[str] = None,  # "day"/"month"/"year"
        safesearch: int = 0,  # 0=关闭, 1=中等, 2=严格
        ctx: Optional[Context] = None
) -> str:
    """
    何时使用：
      - 需要通用网页、图片、视频、新闻等内容检索时
      - 需要多语言、多分类、时间过滤等高级搜索能力时

    参数说明：
      query: 搜索关键词或短语（必需）
      categories: 搜索分类（可选，字符串），如 general, images, videos, news, music, files, social, it, map, science，可用逗号分隔多分类
      engines: 指定搜索引擎（可选，字符串），如 "google,bing"
      language: 语言代码（可选，字符串），如 zh-CN, en, all
      pageno: 页码（可选，整数），默认为1
      time_range: 时间范围过滤（可选，字符串），在day, month, year中选择
      safesearch: 安全搜索级别（可选，整数），0=关闭，1=中等，2=严格
      ctx: MCP上下文（内部使用）

    返回值：
      JSON格式，字段包括：title, url, content, engine, category, suggestions, infoboxes

    示例：
      - search_web("Python编程教程")
      - search_web("machine learning", language="en")
      - search_web("最新AI技术", time_range="month")
      - search_web("猫咪图片", categories="images,general")
      - search_web("技术新闻", engines="google,bing", categories="news")
    """
    if not query.strip():
        raise ValueError("搜索查询不能为空")
    if ctx:
        await ctx.info(f"执行搜索: {query}")
    params = {
        "q": query,
        "format": "json",
        "categories": categories,
        "language": language,
        "pageno": pageno,
        "safesearch": safesearch
    }
    if engines:
        params["engines"] = engines
    if time_range:
        params["time_range"] = time_range
    try:
        data = await make_searxng_request("/search", params, ctx)
        results = []
        for item in data.get("results", [])[:config.max_results]:
            result = SearchResult(
                title=item.get("title", ""),
                url=item.get("url", ""),
                content=item.get("content", ""),
                engine=item.get("engine", ""),
                category=item.get("category", "")
            )
            results.append(result)
        response = SearchResponse(
            query=query,
            number_of_results=len(results),
            results=results,
            suggestions=data.get("suggestions", []),
            infoboxes=data.get("infoboxes", [])
        )
        if ctx:
            await ctx.info(f"搜索完成，找到 {len(results)} 个结果")
        return response.model_dump_json(indent=2)
    except Exception as e:
        if ctx:
            await ctx.error(f"搜索失败: {str(e)}")
        raise


# MCP工具包装
@mcp.tool(
    description="通用网络搜索工具，支持多分类、多语言、时间过滤等高级参数，适用于大多数网页/图片/新闻/视频检索场景。参数类型均为字符串或整数，详见注释。")
async def search_web(
        query: str,
        categories: str = "general",
        engines: Optional[str] = None,
        language: str = "all",
        pageno: int = 1,
        time_range: Optional[str] = None,
        safesearch: int = 0,
        ctx: Optional[Context] = None
) -> str:
    """
    通用网络搜索工具，使用SearXNG搜索网页内容，支持多种搜索引擎和高级过滤选项

    何时使用：
      - 需要通用网页、图片、视频、新闻等内容检索时
      - 需要多语言、多分类、时间过滤等高级搜索能力时

    Args:
        query: 搜索查询字符串（必需）- 要搜索的关键词或短语
        categories: 搜索分类（可选）- 指定搜索类别，如 "general,images,videos,news,music,files,social,it,map,science"，可用逗号分隔多分类
        engines: 指定搜索引擎（可选）- 指定使用的搜索引擎，如 "google,bing,duckduckgo"
        language: 语言代码（可选）- 指定搜索语言，如 "zh-CN"（中文简体）、"en"（英文）、"all"（所有语言）
        pageno: 页码（可选）- 获取指定页面的结果，默认为1
        time_range: 时间范围过滤（可选）- 限制结果的时间范围，只能在"day"（一天内）、"month"（一月内）、"year"（一年内）中选择
        safesearch: 安全搜索级别（可选）- 0=关闭，1=中等，2=严格，默认为0
        ctx: MCP上下文（内部使用）

    返回值：
      JSON格式，字段包括：title, url, content, engine, category, suggestions, infoboxes

    示例：
      - search_web("Python编程教程")
      - search_web("machine learning", language="en")
      - search_web("最新AI技术", time_range="month")
      - search_web("猫咪图片", categories="images,general")
      - search_web("技术新闻", engines="google,bing", categories="news")
    """
    return await search_web_impl(
        query=query,
        categories=categories,
        engines=engines,
        language=language,
        pageno=pageno,
        time_range=time_range,
        safesearch=safesearch,
        ctx=ctx
    )


@mcp.tool(
    description="指定网站内内容搜索工具，仅返回特定site下的结果，适合定向查找某站内容。参数类型均为字符串或整数，详见注释。")
async def search_site(
        query: str,
        site: str,
        categories: str = "general",
        engines: Optional[str] = None,
        language: str = "all",
        pageno: int = 1,
        time_range: Optional[str] = None,
        safesearch: int = 0,
        ctx: Optional[Context] = None
) -> str:
    """
    何时使用：
      - 只想在某个特定网站（如wikipedia.org、zhihu.com、github.com）内检索内容时
      - 需要获取某网站下的相关文章、问答、文档、新闻等

    Args:
        query: 搜索关键词或短语（必需）
        site: 需要限定搜索的网站域名（必需），如 "wikipedia.org"、"zhihu.com"
        categories: 搜索分类（可选），如 "general,news,images"，默认general
        engines: 指定搜索引擎（可选），如 "google,bing"
        language: 语言代码（可选），如 "zh-CN"、"en"、"all"
        pageno: 页码（可选），默认为1
        time_range: 时间范围过滤（可选），只能在"day"/"month"/"year"中选择
        safesearch: 安全搜索级别（可选），0=关闭，1=中等，2=严格
        ctx: MCP上下文（内部使用）

    返回值：
      JSON格式，仅包含指定网站下的内容，字段同search_web

    示例：
      - search_site("大模型原理", site="wikipedia.org")
      - search_site("AI安全", site="zhihu.com", language="zh-CN")
      - search_site("python教程", site="github.com", categories="general,files")
    """
    if not query.strip():
        raise ValueError("搜索关键词不能为空")
    if not site.strip():
        raise ValueError("site参数不能为空")
    site_query = f"site:{site} {query.strip()}"
    return await search_web_impl(
        query=site_query,
        categories=categories,
        engines=engines,
        language=language,
        pageno=pageno,
        time_range=time_range,
        safesearch=safesearch,
        ctx=ctx
    )


def main():
    """主入口点函数，用于pyproject.toml中的脚本入口"""
    print("启动SearXNG MCP服务器...")
    print(f"SearXNG实例: {config.instance_url}")
    print("可用工具: search_web, search_site")
    print("使用Ctrl+C停止服务器")

    try:
        mcp.run()
    except KeyboardInterrupt:
        print("\n服务器已停止")


if __name__ == "__main__":
    main()