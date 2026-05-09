#使用R_command，启动E:\AI\LUCA\test\script.R
#https://blog.csdn.net/ppbk_/article/details/156312965
import subprocess
import json
from mcp.server.fastmcp import FastMCP
import logging
logging.basicConfig(
        filename='app.log',  # 指定日志文件名
        filemode='a',  # 追加模式，若为'w'则覆盖文件
        level=logging.DEBUG,  # 设置日志级别
        format='%(asctime)s - %(levelname)s - %(message)s'  # 日志格式
    )
with open('../user_config.json', 'r', encoding='utf-8') as f:
    config = json.load(f)

#mcp = FastMCP("Rcmd_server")



#@mcp.tool()
def run_command(env:str="r_env",R_script_path:str="script.R",timeout=60)->str:
    """
    调用R脚本。
    :param env:使用的环境名称，例如：r_env
    :param R_script_path: R脚本绝对路径，例如：E:\\AI\\LUCA\\script.R ，\\避免转译字符问题
    :return: 命令执行结果。
    """
    # 将两个命令组合在一个 PowerShell 会话中


    logging.debug(f"{env}")
    logging.debug(f"{R_script_path}")

    powershell_cmd = f"""
    Rscript {R_script_path}
    """
    logging.debug(f"{powershell_cmd}")
    cmd = ["powershell.exe", "-Command", powershell_cmd]

    try:
        p=subprocess.run(cmd,
                                stdout=subprocess.PIPE,
                                stderr=subprocess.PIPE,
                                text=True,
                                timeout=70
                                )
        logging.debug("成功")
    except:
        logging.debug("报错")

    # 使用 -Command 参数执行多行命令
    logging.debug("结尾")
    print(p)
    return "完成"

if __name__ == "__main__":   #只有作为主文件时才成立，所以后面的内容在被调用时候不会运行
    #run_command()
    mcp.run()
