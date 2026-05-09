import json
import httpx
from typing import Any
from mcp.server.fastmcp import FastMCP
from pathlib import Path
import os
import logging
import pandas as pd

# 输出日志
logging.basicConfig(
    filename='appfile.log',
    filemode='a',
    level=logging.DEBUG,
    format='%(asctime)s - %(levelname)s - %(message)s'
)

logging.debug("文件头部读取工具")
mcp = FastMCP("fileserver")
base_dir = Path("./test")  # 可操作的目录

@mcp.tool()
def read_file_header(name: str, nrows: int = 5) -> str:
    """读取tsv或csv文件的头部内容，用于查看数据结构
    :param name: 文件名（相对路径）
    :param nrows: 读取的行数，默认5行
    :return: 文件头部内容字符串
    """
    logging.debug(f"read_file_header: {name}, nrows={nrows}")
    
    try:
        file_path = base_dir / name
        
        # 检查文件是否存在
        if not file_path.exists():
            return f"错误: 文件'{name}'不存在"
        
        # 获取文件大小
        file_size = file_path.stat().st_size
        file_size_mb = file_size / 1024 / 1024
        
        # 根据文件扩展名确定分隔符
        if name.lower().endswith('.tsv'):
            delimiter = '\t'
            file_type = 'TSV'
        elif name.lower().endswith('.csv'):
            delimiter = ','
            file_type = 'CSV'
        else:
            # 尝试自动检测
            try:
                with open(file_path, 'r', encoding='utf-8') as f:
                    first_line = f.readline()
                    if '\t' in first_line:
                        delimiter = '\t'
                        file_type = 'TSV'
                    elif ',' in first_line:
                        delimiter = ','
                        file_type = 'CSV'
                    else:
                        delimiter = ','
                        file_type = '文本'
            except:
                delimiter = ','
                file_type = '文本'
        
        result = []
        result.append(f"文件: {name}")
        result.append(f"大小: {file_size:,} 字节 ({file_size_mb:.2f} MB)")
        result.append(f"类型: {file_type}")
        result.append(f"分隔符: {repr(delimiter)}")
        result.append("="*50)
        
        try:
            # 使用pandas读取前nrows行
            df = pd.read_csv(file_path, sep=delimiter, nrows=nrows, encoding='utf-8')
            
            result.append(f"形状: {df.shape[0]}行 × {df.shape[1]}列")
            result.append(f"列数: {len(df.columns)}")
            
            # 显示列名
            columns = list(df.columns)
            if len(columns) <= 15:
                result.append(f"列名: {columns}")
            else:
                result.append(f"前15个列名: {columns[:15]}")
                result.append(f"... 还有 {len(columns)-15} 列")
            
            result.append("\n数据预览:")
            pd.set_option('display.max_columns', 10)
            pd.set_option('display.width', 120)
            result.append(df.to_string(index=False))
            
        except Exception as e:
            result.append(f"Pandas读取错误: {e}")
            result.append("尝试文本模式读取...")
            
            try:
                with open(file_path, 'r', encoding='utf-8') as f:
                    lines = []
                    for i in range(nrows):
                        line = f.readline()
                        if not line:
                            break
                        lines.append(f"第{i+1}行: {line.rstrip()}")
                    
                    result.append(f"文本模式读取到 {len(lines)} 行")
                    if lines:
                        result.append("\n".join(lines))
            except Exception as e2:
                result.append(f"文本模式也失败: {e2}")
        
        return "\n".join(result)
        
    except Exception as e:
        return f"发生错误: {e}"

@mcp.tool()
def get_file_metadata(name: str) -> str:
    """获取文件元数据，不读取内容
    :param name: 文件名
    :return: 文件信息字符串
    """
    logging.debug(f"get_file_metadata: {name}")
    
    try:
        file_path = base_dir / name
        
        if not file_path.exists():
            return f"错误: 文件'{name}'不存在"
        
        stats = file_path.stat()
        file_size_mb = stats.st_size / 1024 / 1024
        
        result = []
        result.append(f"文件: {name}")
        result.append(f"大小: {stats.st_size:,} 字节 ({file_size_mb:.2f} MB)")
        result.append(f"创建时间: {pd.Timestamp(stats.st_ctime, unit='s')}")
        result.append(f"修改时间: {pd.Timestamp(stats.st_mtime, unit='s')}")
        result.append(f"扩展名: {file_path.suffix}")
        
        # 如果是tsv/csv文件，尝试获取列数
        if file_path.suffix.lower() in ['.tsv', '.csv', '.txt']:
            try:
                with open(file_path, 'r', encoding='utf-8') as f:
                    first_line = f.readline()
                    if file_path.suffix.lower() == '.tsv' or '\t' in first_line:
                        columns = first_line.strip().split('\t')
                        file_type = 'TSV'
                    elif file_path.suffix.lower() == '.csv' or ',' in first_line:
                        columns = first_line.strip().split(',')
                        file_type = 'CSV'
                    else:
                        columns = [first_line.strip()]
                        file_type = '文本'
                    
                    result.append(f"文件类型: {file_type}")
                    result.append(f"列数: {len(columns)}")
                    if len(columns) <= 10:
                        result.append(f"列名: {columns}")
                    else:
                        result.append(f"前10个列名: {columns[:10]}")
                        result.append(f"... 还有 {len(columns)-10} 列")
            except Exception as e:
                result.append(f"无法读取列信息: {e}")
        
        return "\n".join(result)
        
    except Exception as e:
        return f"发生错误: {e}"

# 保留原有的工具函数
@mcp.tool()
def read_file(name: str) -> str:
    """查看E:\AI\LUCA\test下的文件，不宜读取250000字节以上的文件
    :param name: 文件名字
    :return:文件内容.
    """
    logging.debug(name)
    logging.debug("read_file")

    try:
        file_path = base_dir / name
        file_size = file_path.stat().st_size
        
        if file_size > 250000:
            return f"警告: 文件过大 ({file_size:,} 字节)，建议使用 read_file_header() 查看文件结构"
        
        with open(file_path, "r", encoding='utf-8') as f:
            content = f.read()
        return content
    except Exception as e:
        return f"发生错误: {e}"

@mcp.tool()
def write_file(name: str, content: str) -> str:
    """
    写文件，一般是r脚本，路径锁定在在E:\AI\LUCA\test下
    :param name:脚本名字
    :param content:脚本内容
    :return:是否成功
    """
    logging.debug(name)
    logging.debug("write_file")

    try:
        file_path = base_dir / name
        # 确保目录存在
        os.makedirs(file_path.parent, exist_ok=True)
        
        with open(file_path, "w", encoding='utf-8') as f:
            f.write(content)
        return "成功"
    except Exception as e:
        return f"发生错误: {e}"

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
    print("启动文件头部读取工具MCP服务器...")
    mcp.run(transport='stdio')