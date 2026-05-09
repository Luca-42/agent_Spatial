#!/bin/bash
#函数：
#conda安装  (功能正常之后添加&> /dev/null)
condainstall(){
    #conda config --add channels https://mirrors.tuna.tsinghua.edu.cn/anaconda/pkgs/main &> /dev/null
    #conda config --add channels https://mirrors.tuna.tsinghua.edu.cn/anaconda/pkgs/free &> /dev/null
    #conda config --add channels https://mirrors.tuna.tsinghua.edu.cn/anaconda/pkgs/r &> /dev/null
    #conda config --add channels https://mirrors.tuna.tsinghua.edu.cn/anaconda/pkgs/pro &> /dev/null
    #conda config --add channels https://mirrors.tuna.tsinghua.edu.cn/anaconda/pkgs/msys2 &> /dev/null
    #通过匹配到的版本自动下载
    small=$(echo "$1" | tr '[:upper:]' '[:lower:]')
    if conda install -y -c conda-forge $small ; then
        echo "conda安装$1成功"
        return 0
    else
        pack1="r-$small"
        if conda install -y -c conda-forge $pack1 ; then
            echo "conda安装$1成功"
            return 0
        else
            echo "bioconda安装$1失败"
            return 1

        fi

    fi
}

biocondainstall(){
    #conda config --add channels https://mirrors.tuna.tsinghua.edu.cn/anaconda/pkgs/main &> /dev/null
    #conda config --add channels https://mirrors.tuna.tsinghua.edu.cn/anaconda/pkgs/free &> /dev/null
    #conda config --add channels https://mirrors.tuna.tsinghua.edu.cn/anaconda/pkgs/r &> /dev/null
    #conda config --add channels https://mirrors.tuna.tsinghua.edu.cn/anaconda/pkgs/pro &> /dev/null
    #conda config --add channels https://mirrors.tuna.tsinghua.edu.cn/anaconda/pkgs/msys2 &> /dev/null
    #通过匹配到的版本自动下载
    small=$(echo "$1" | tr '[:upper:]' '[:lower:]')
    if conda install -y -c bioconda $small ; then
        echo "bioconda安装$1成功"
        return 0
    else
        pack2="bioconductor-$small"
        if conda install -y -c bioconda $pack2 ; then
            echo "bioconda安装$1成功"
            return 0
        else
            echo "bioconda安装$1失败"
            return 1
        fi
    fi
}
#remotes包安装
remotesinstall(){
    #获取相对路径
    DIR=$(dirname $(readlink -f $0)) 
    #查询   #有什么办法完全静默的同时返回值？
    packge=$(Rscript $DIR/remotesinstall.R "$1")  
    echo "$1的GitHub库是$packge"
    if Rscript -e "library($1)" &> /dev/null; then
        echo "remotes安装$1成功"
        return 0
    else
        echo "remotes安装$1失败"
        return 1
    fi
}

#devtools安装
devtoolsinstall(){
    #获取相对路径
    DIR=$(dirname $(readlink -f $0)) 
    #查询   #有什么办法完全静默的同时返回值？
    packge=$(Rscript $DIR/devtoolsinstall.R "$1")  
    echo "$1的GitHub库是$packge"
    if Rscript -e "library($1)" &> /dev/null; then
        echo "devtools安装$1成功"
        return 0
    else
        echo "devtools安装$1失败"
        return 1
    fi
}
#installpackage包安装 
packageinstall(){
    Rscript -e "install.packages('$1',dependencies = TRUE, upgrade = 'never',repos='https://mirrors.tuna.tsinghua.edu.cn/CRAN/')" &> /dev/null
    if Rscript -e "library($1) "&> /dev/null; then

        echo "installpackage安装$1成功"
        return 0
    else
        echo "installpackage安装$1失败"
        return 1
    fi
}

pipinstall(){
    if pip install $1 -y -i https://pypi.tuna.tsinghua.edu.cn/simple  &> /dev/null; then  #清华源
        echo "pip安装$1成功"
        return 0
    else
        echo "pip安装$1失败"
        return 1
    fi
}
#BiocManager安装包
BiocManagerinstall(){
    Rscript -e "BiocManager::install('$1', dependencies = TRUE,site_repository = 'https://mirrors.tuna.tsinghua.edu.cn/CRAN')" &> /dev/null
    if Rscript -e "library($1) "&> /dev/null; then

        echo "installpackage安装$1成功"
        return 0
    else
        echo "installpackage安装$1失败"
        return 1
    fi
}
spin() {
    local -a marks=( '/' '-' '\' '|' )
    while :; do
        printf '%s\r' "${marks[i++ % ${#marks[@]}]}"
        sleep 0.1
    done
}

# 函数名数组
functions=(remotesinstall packageinstall BiocManagerinstall condainstall biocondainstall pipinstall )

#主程序!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
#conda初始化
conda_base=$(conda info --base)
source $conda_base/etc/profile.d/conda.sh

echo "请从以下conda源中选择您需要的(一开始选择默认源，如果安装失败可以尝试):
默认源            [0]
不变化            [1]
清华源            [2]
南科大            [3]
中科大            [4]
例子：
想要使用清华源，输入：2
"
read -a channel
case $channel in 
"0")
    conda config --remove-key channels  # 删除所有自定义频道
    conda config --add channels defaults  # 添加默认频道
    ;;
"1")
    :
    ;;
"2")
    conda config --add channels https://mirrors.tuna.tsinghua.edu.cn/anaconda/pkgs/main &> /dev/null
    conda config --add channels https://mirrors.tuna.tsinghua.edu.cn/anaconda/pkgs/free &> /dev/null
    conda config --add channels https://mirrors.tuna.tsinghua.edu.cn/anaconda/pkgs/r &> /dev/null
    conda config --add channels https://mirrors.tuna.tsinghua.edu.cn/anaconda/pkgs/pro &> /dev/null
    conda config --add channels https://mirrors.tuna.tsinghua.edu.cn/anaconda/pkgs/msys2 &> /dev/null
    ;;
"3")
    conda config --add channels https://mirrors.sustech.edu.cn/anaconda/pkgs/main/
    conda config --add channels https://mirrors.sustech.edu.cn/anaconda/pkgs/free/
    conda config --add channels https://mirrors.sustech.edu.cn/anaconda/pkgs/r/
    conda config --add channels https://mirrors.sustech.edu.cn/anaconda/pkgs/msys2/
    ;;
"4")
    conda config --add channels https://mirrors.ustc.edu.cn/anaconda/pkgs/main/
    conda config --add channels https://mirrors.ustc.edu.cn/anaconda/pkgs/free/
    conda config --add channels https://mirrors.ustc.edu.cn/anaconda/pkgs/r/
    conda config --add channels https://mirrors.ustc.edu.cn/anaconda/pkgs/msys2/
    ;;
esac

# conda env list   #取消注释可以显示所有环境
read -r -p "您要使用的环境：" environmentname
echo "注意！可能会自动更新相关包，进而影响环境，注意备份您的环境"

#read -r -p "注意！可能会自动更新相关包，进而影响环境，是否备份您的环境[n/y]" judge
#if [judge=y] ;then


#输入想安装的包与版本
echo "您要安装的包：（包之间空格隔开，等号后面加版本）"
packagenames=()
read -a packagenames

#可以添加一个备份的步骤
if conda activate $environmentname &> /dev/null ;then
    echo "成功启动环境：$environmentname"
else
    echo "启动失败：$environmentname不存在,请创建"
    exit 1 
fi

#加一个拉取表单自动下载的功能

#使用各种程序循环安装
echo "开始安装，您可以离开了"
spin &
spin_pid=$!

for packages in "${packagenames[@]}" ;do #循环安装包
    for f in "${functions[@]}"; do   #循环使用函数,同时判断返回值
        $f $packages   
        if  [ $? -eq  0 ]; then
            break
        fi
    done
done

# 停止旋转图标
kill $spin_pid