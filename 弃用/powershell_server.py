#写两个模式,根据config注入决定模式选择
import subprocess
import json
from mcp.server.fastmcp import FastMCP
import re

mcp = FastMCP("powershellserver")

# 从json文件读取模式选择
with open('config.json', 'r', encoding='utf-8') as f:
    config = json.load(f)
mode=config["powershell"]["mode"]

DANGEROUS_PATTERNS = [
    # 删除操作
    (r'Remove-Item\s+.*-Recurse', '危险删除操作（带递归）'),
    (r'rm\s+.*-r', '危险删除操作（递归）'),
    (r'del\s+.*/s', '危险删除操作（包括子目录）'),
    (r'Format-Volume', '磁盘格式化操作'),

    # 系统关键操作
    (r'Disable-ComputerRestore', '禁用系统还原'),

    # 网络敏感操作
    (r'Invoke-WebRequest.*-OutFile.*\.(exe|msi|bat|ps1)', '下载可执行文件'),
    (r'iwr.*-OutFile.*\.(exe|msi|bat|ps1)', '下载可执行文件（别名）'),

    # 执行外部程序
    (r'Start-Process.*\.(exe|msi)', '启动外部可执行程序'),

    # PowerShell危险指令
    (r'Invoke-Expression\s+.*http', '执行远程代码'),
    (r'IEX\s+.*http', '执行远程代码（别名）'),
    (r'powershell\s+-EncodedCommand', '执行编码命令'),
    (r'New-Object.*Net\.WebClient', '创建Web客户端对象'),

    # 注册表操作
    (r'Remove-ItemProperty.*HKLM', '删除系统注册表项'),
    (r'Remove-ItemProperty.*HKCU', '删除用户注册表项'),
    (r'Set-ItemProperty.*HKLM.*-Force', '强制修改系统注册表'),

    # 用户和权限操作
    (r'net\s+user.*/add', '添加用户'),
    (r'net\s+localgroup.*administrators.*/add', '添加到管理员组'),

    # 防火墙操作
    (r'Disable-NetFirewallRule.*-All', '禁用所有防火墙规则'),
    (r'Set-NetFirewallProfile.*-Enabled\s+False', '禁用防火墙'),

    # 文件系统危险操作
    (r'Set-Location\s+C:\\Windows\\System32', '进入系统目录'),
    (r'cd\s+C:\\Windows\\System32', '进入系统目录'),
]
WHITELIST_PATTERNS = [
    r'Get-Process',
    r'Get-Service',
    r'Get-Command',
    r'Get-Help',
    r'Get-ChildItem',
    r'ls\s+',
    r'pwd',
    r'whoami',
    r'systeminfo',
    r'hostname',
    r'date',
    r'time',
    r'echo\s+',
    r'Write-Output',
    r'Select-String',
    r'Where-Object',
    r'ForEach-Object',
]

#安全模式
def safe():  #直接用现成的
    print("构建mcp安全模式")
    def is_command_safe(command):
        """
        检查命令是否安全
        :param command: 要检查的命令
        :return: (是否安全)
        """
        for pattern in WHITELIST_PATTERNS:
            if re.search(pattern, command, re.IGNORECASE):
                return True, "白名单命令"


def free():
    print("构建mcp自由模式")

    # 危险指令模式定义（可根据需要扩展）

    def is_command_safe(command):
        """
        检查命令是否安全
        :param command: 要检查的命令
        :return: (是否安全, 过滤原因)
        """
        # 清理命令（移除多余空格）
        cleaned_command = ' '.join(command.split()).lower()

        # 命令长度检查（防止超长恶意命令）
        if len(command) > 1000:
            return False, "安全过滤：命令过长（超过1000字符）"

        # 检查危险模式
        for pattern, reason in DANGEROUS_PATTERNS:
            if re.search(pattern, command, re.IGNORECASE):
                return False, f"安全过滤：检测到{reason}"

        # 额外安全检查
        dangerous_keywords = [
            ('format', '磁盘格式化'),
            ('shutdown', '关机'),
            ('restart', '重启'),
            ('remove', '删除'),
            ('delete', '删除'),
            ('kill', '终止进程'),
            ('stop-service', '停止服务'),
            ('uninstall', '卸载'),
            ('invoke-expression', '执行表达式'),
            ('iex', '执行表达式'),
            ('encodedcommand', '编码命令'),
            ('bypass', '绕过执行策略'),
            ('unrestricted', '无限制执行'),
            ('download', '下载文件'),
            ('upload', '上传文件'),
            ('hklm', '系统注册表'),
            ('reg delete', '删除注册表'),
        ]

        # 检查危险关键词（需要上下文判断）
        for keyword, reason in dangerous_keywords:
            pattern = rf'\b{keyword}\b'
            if re.search(pattern, cleaned_command, re.IGNORECASE):
                # 进一步检查上下文，排除强行执行的命令
                if re.search(rf'{keyword}.*-force', cleaned_command, re.IGNORECASE):
                    return False, f"安全过滤：检测到危险的{reason}操作（带-force参数）"
                if re.search(rf'{keyword}.*-recurse', cleaned_command, re.IGNORECASE):
                    return False, f"安全过滤：检测到危险的{reason}操作（带-recurse参数）"

        # 检查路径操作
        system_keywords = [
            r'c:\\windows\\system32',
            r'c:\\windows\\syswow64',
            r'c:\\boot',
            r'c:\\program files',
            r'c:\\programdata',
        ]

        for path in system_keywords:
            if re.search(rf'set-location.*{path}', cleaned_command, re.IGNORECASE):
                return False, f"安全过滤：禁止进入系统目录 {path}"

        return True, "安全检查通过"

    @mcp.tool()
    def execute_powershell(command_script):
        """
        执行PowerShell命令或脚本。
        :param command_script: 要执行的PowerShell命令字符串。
        :return: 命令执行结果（成功时为标准输出，失败时为错误信息）。
        """
        try:
            # 安全检查
            is_safe, reason = is_command_safe(command_script)
            if not is_safe:
                return f"命令被安全过滤阻止：{reason}\n命令：{command_script[:200]}{'...' if len(command_script) > 200 else ''}"

            # 限制执行时间
            timeout = 30

            # 使用powershell.exe执行命令，捕获输出和错误
            result = subprocess.run(
                ['powershell.exe', '-Command', command_script],
                capture_output=True,
                text=True,
                encoding='utf-8',
                errors='ignore',
                check=False,  # 不抛出异常，手动处理
                timeout=timeout,
                shell=False  # 避免shell注入
            )

            # 检查返回码
            if result.returncode == 0:
                output = result.stdout.strip()
                if not output:
                    output = "命令执行成功，无输出"
                return output
            else:
                error_msg = result.stderr.strip() or f"命令执行失败，返回码：{result.returncode}"
                return f"PowerShell执行错误: {error_msg}"

        except subprocess.TimeoutExpired:
            return "错误：命令执行超时（30秒）"
        except Exception as e:
            return f"执行过程发生异常: {str(e)}"

    return execute_powershell

def mode():
    if mode=="safe":
        print("安全模式")
        safe()
    else:
        print("自由模式")
        free()
mode()
if __name__ == "__main__":   #只有作为主文件时才成立，所以后面的内容在被调用时候不会运行
    mcp.run(transport='stdio')