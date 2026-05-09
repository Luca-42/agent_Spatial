from fastmcp import FastMCP
mcp = FastMCP("Demo")
@mcp.tool
def hello(name: str) -> str:
   return f"Hello, {name}!"
if __name__ == "__main__":
   mcp.run(transport="streamable-http", host="127.0.0.1", port=25822, path="/mcp")