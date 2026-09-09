import argparse
import os
import random
import time
import subprocess
import matplotlib.pyplot as plt
import tempfile  # 新增：用于临时文件处理
from typing import Union, List, Tuple
# 解决Matplotlib中文乱码问题
plt.rcParams["font.family"] = ["SimHei", "Microsoft YaHei"]  # 适配不同系统的中文字体
plt.rcParams["axes.unicode_minus"] = False  # 解决负号显示问题

class SM3:
    """SM3哈希算法实现类，遵循国密GM/T 0004-2012标准"""
    # 初始向量IV（标准规定的8个32位无符号整数）
    _INIT_IV: List[int] = [
        0x7380166F, 0x4914B2B9, 0x172442D7, 0xDA8A0600,
        0xA96F30BC, 0x163138AA, 0xE38DEE4D, 0xB0FB0E4E
    ]

    # 常量T（前16轮使用T1，后48轮使用T2）
    _T: List[int] = [0x79CC4519] * 16 + [0x7A879D8A] * 48

    @classmethod
    def compute_hash(cls, input_data: Union[bytes, str], encoding: str = 'utf-8') -> str:
        """
        计算输入数据的SM3哈希值
        :param input_data: 字符串或字节串输入
        :param encoding: 字符串编码方式，默认UTF-8
        :return: 64位十六进制哈希字符串
        """
        # 处理输入类型：字符串转字节流，字节流直接使用
        if isinstance(input_data, str):
            data_bytes = input_data.encode(encoding, errors='strict')
        elif isinstance(input_data, bytes):
            data_bytes = input_data
        else:
            raise TypeError("输入必须是字符串或字节串")

        # 消息填充：补位至512bit的整数倍（核心步骤1）
        padded_data = cls._pad_message(data_bytes)

        # 拆分消息为512bit分组（核心步骤2）
        blocks = cls._split_into_blocks(padded_data)

        # 初始化压缩向量，逐分组进行压缩计算（核心步骤3）
        current_iv = cls._INIT_IV.copy()
        for block in blocks:
            # 分组扩展生成W和W'数组
            w, w_prime = cls._extend_block(block)
            # 压缩分组并更新当前IV
            current_iv = cls._compress_block(current_iv, w, w_prime)

        # 转换为64位十六进制字符串返回
        return ''.join(f"{word:08x}" for word in current_iv)

    # ------------------------------ 消息填充模块 ------------------------------
    @staticmethod
    def _pad_message(data: bytes) -> bytes:
        """
        消息填充（遵循标准5.1节）
        :param data: 原始字节数据
        :return: 填充后的字节数据
        """
        # 计算原始消息长度（以bit为单位）
        data_len_bits = len(data) * 8

        # 第一步：补1个"1"bit（通过0x80字节实现，二进制为10000000）
        padded = data + b'\x80'

        # 第二步：补0字节，直到总长度模64等于56（预留8字节存储长度）
        while (len(padded) % 64) != 56:
            padded += b'\x00'  # 每次补1个0字节，直到满足条件

        # 第三步：补64bit原始长度（大端序，确保跨平台一致性）
        padded += data_len_bits.to_bytes(8, byteorder='big', signed=False)

        # 验证填充结果：总长度必须是512bit的整数倍，否则抛出断言错误
        assert len(padded) * 8 % 512 == 0, "填充后长度不符合SM3标准"
        return padded

    # ------------------------------ 分组处理模块 ------------------------------
    @staticmethod
    def _split_into_blocks(padded_data: bytes) -> List[bytes]:
        """
        拆分填充后的数据为512bit分组
        :param padded_data: 填充后的字节数据
        :return: 512bit分组列表（每个分组64字节）
        """
        block_size = 64  # 512bit = 64字节，定义分组大小常量
        # 按64字节步长拆分数据，生成分组列表
        blocks = [
            padded_data[i:i + block_size]
            for i in range(0, len(padded_data), block_size)
        ]

        # 校验每个分组的长度是否为64字节，确保拆分正确
        for block in blocks:
            assert len(block) == block_size, f"分组长度错误：{len(block)}字节（预期64字节）"
        return blocks

    @classmethod
    def _extend_block(cls, block: bytes) -> Tuple[List[int], List[int]]:
        """
        分组扩展生成W和W'数组（遵循标准5.2节）
        :param block: 64字节的512bit分组
        :return: W数组（68个32位整数）、W'数组（64个32位整数）
        """
        # 第一步：提取W[0..15]（将分组按4字节拆分，转换为大端序32位整数）
        w = []
        for j in range(16):
            # 截取4字节子串，转换为大端序整数
            word = int.from_bytes(block[j * 4:(j + 1) * 4], byteorder='big')
            w.append(word & 0xFFFFFFFF)  # 保留32位无符号整数

        # 第二步：扩展W[16..67]（共52个元素，使用标准扩展公式）
        for j in range(16, 68):
            # 计算扩展公式的第一部分：W[j-16] ^ W[j-9] ^ (W[j-3]循环左移15位)
            term1 = w[j - 16] ^ w[j - 9] ^ cls._rotate_left(w[j - 3], 15)
            # 应用置换函数P1
            p1_result = cls._permutation_p1(term1)
            # 计算扩展公式的第二部分：W[j-13]循环左移7位
            term2 = cls._rotate_left(w[j - 13], 7)
            # 合并计算W[j]，保留32位
            w_j = p1_result ^ term2 ^ w[j - 6]
            w.append(w_j & 0xFFFFFFFF)

        # 第三步：生成W'[0..63]（W[j] ^ W[j+4]，增强数据混淆）
        w_prime = [w[j] ^ w[j + 4] for j in range(64)]

        return w, w_prime

    # ------------------------------ 压缩函数模块 ------------------------------
    @classmethod
    def _compress_block(cls, iv: List[int], w: List[int], w_prime: List[int]) -> List[int]:
        """
        压缩函数（遵循标准5.3节）
        :param iv: 8个32位整数的初始向量
        :param w: 68个32位整数的扩展数组
        :param w_prime: 64个32位整数的扩展数组
        :return: 压缩后的8个32位整数向量
        """
        # 初始化8个工作寄存器（A-H对应IV的8个元素）
        a, b, c, d, e, f, g, h = iv

        # 执行64轮迭代计算（核心压缩逻辑）
        for j in range(64):
            # 计算SS1：((A循环左移12位) + E + (T[j]循环左移j%32位)) 循环左移7位
            a_rot12 = cls._rotate_left(a, 12)
            t_rot = cls._rotate_left(cls._T[j], j % 32)
            ss1_inner = (a_rot12 + e + t_rot) & 0xFFFFFFFF  # 保留32位
            ss1 = cls._rotate_left(ss1_inner, 7)

            # 计算SS2：SS1 ^ (A循环左移12位)
            ss2 = ss1 ^ a_rot12

            # 计算TT1：FFj(A,B,C) + D + SS2 + W'[j]
            ff_j = cls._boolean_ff(j, a, b, c)
            tt1 = (ff_j + d + ss2 + w_prime[j]) & 0xFFFFFFFF

            # 计算TT2：GGj(E,F,G) + H + SS1 + W[j]
            gg_j = cls._boolean_gg(j, e, f, g)
            tt2 = (gg_j + h + ss1 + w[j]) & 0xFFFFFFFF

            # 更新工作寄存器（按标准顺序更新）
            d, c, b, a = c, cls._rotate_left(b, 9), a, tt1
            h, g, f, e = g, cls._rotate_left(f, 19), e, cls._permutation_p0(tt2)

        # 压缩结果与原始IV异或，生成新的向量返回
        return [
            a ^ iv[0], b ^ iv[1], c ^ iv[2], d ^ iv[3],
            e ^ iv[4], f ^ iv[5], g ^ iv[6], h ^ iv[7]
        ]

    # ------------------------------ 工具函数模块 ------------------------------
    @staticmethod
    def _rotate_left(x: int, k: int) -> int:
        """
        32位循环左移操作
        :param x: 待移位的32位整数
        :param k: 移位位数
        :return: 移位后的32位整数
        """
        x &= 0xFFFFFFFF  # 确保x是32位无符号整数
        return ((x << k) | (x >> (32 - k))) & 0xFFFFFFFF  # 循环左移核心逻辑

    @staticmethod
    def _permutation_p0(x: int) -> int:
        """置换函数P0（标准定义：x ^ (x循环左移9位) ^ (x循环左移17位)）"""
        return x ^ SM3._rotate_left(x, 9) ^ SM3._rotate_left(x, 17)

    @staticmethod
    def _permutation_p1(x: int) -> int:
        """置换函数P1（标准定义：x ^ (x循环左移15位) ^ (x循环左移23位)）"""
        return x ^ SM3._rotate_left(x, 15) ^ SM3._rotate_left(x, 23)

    @staticmethod
    def _boolean_ff(j: int, x: int, y: int, z: int) -> int:
        """
        布尔函数FFj（分轮次使用不同逻辑）
        :param j: 迭代轮次（0-63）
        :param x/y/z: 32位整数输入
        :return: 计算结果
        """
        # 前16轮使用异或逻辑，后48轮使用与或逻辑
        return x ^ y ^ z if 0 <= j <= 15 else (x & y) | (x & z) | (y & z)

    @staticmethod
    def _boolean_gg(j: int, x: int, y: int, z: int) -> int:
        """
        布尔函数GGj（分轮次使用不同逻辑）
        :param j: 迭代轮次（0-63）
        :param x/y/z: 32位整数输入
        :return: 计算结果
        """
        # 前16轮使用异或逻辑，后48轮使用与或非逻辑
        return x ^ y ^ z if 0 <= j <= 15 else (x & y) | ((~x & 0xFFFFFFFF) & z)

    # ------------------------------ 接口封装 ------------------------------
    @classmethod
    def hash_file(cls, file_path: str) -> str:
        """
        计算文件的SM3哈希值
        :param file_path: 文件路径
        :return: 64位十六进制哈希字符串
        """
        # 校验文件是否存在，不存在则抛出异常
        if not os.path.exists(file_path):
            raise FileNotFoundError(f"文件不存在：{file_path}")
        # 以二进制模式读取文件内容，计算哈希
        with open(file_path, 'rb') as f:
            return cls.compute_hash(f.read())


# ------------------------------ 测试模块 ------------------------------
class SM3Tester:
    """SM3算法测试类：包含雪崩效应、抗碰撞、性能测试"""

    @staticmethod
    def _get_openssl_hash(input_data: Union[str, bytes], is_file: bool = False, encoding: str = 'utf-8') -> str:
        """
        调用OpenSSL获取SM3哈希值（适配Windows：临时文件+绝对路径，避免特殊字符问题）
        :param input_data: 字符串/字节串/文件路径
        :param is_file: 是否为文件输入
        :param encoding: 字符串编码方式
        :return: 64位十六进制哈希字符串
        """
        import tempfile
        import os
        try:
            if is_file:
                # 处理文件输入
                result = subprocess.run(
                    [r"F:\OpenSSL-Win64\bin\openssl.exe", "dgst", "-sm3", input_data],
                    capture_output=True, text=True, check=True
                )
            else:
                # 处理字符串/字节串：写入临时文件（绝对路径）
                if isinstance(input_data, str):
                    data_bytes = input_data.encode(encoding)
                else:
                    data_bytes = input_data

                # 创建临时文件（Windows临时目录，绝对路径）
                with tempfile.NamedTemporaryFile(delete=False, suffix='.tmp', mode='wb') as f:
                    f.write(data_bytes)
                    temp_path = os.path.abspath(f.name)  # 获取绝对路径

                # 调用OpenSSL（使用绝对路径的openssl.exe，避免环境变量问题）
                result = subprocess.run(
                    [r"F:\OpenSSL-Win64\bin\openssl.exe", "dgst", "-sm3", temp_path],
                    capture_output=True, text=True, check=True
                )

                # 删除临时文件
                os.unlink(temp_path)

            # 提取哈希值
            hash_str = result.stdout.strip().split()[-1]
            return hash_str

        except Exception as e:
            print(f"OpenSSL调用失败：{type(e).__name__}: {e}")
            return ""

    @staticmethod
    def test_avalanche_effect():
        """雪崩效应测试：修改'abc'最后一位为'abd'，计算比特差异率"""
        print("\n" + "=" * 80)
        print("开始雪崩效应测试（修改'abc'最后一位为'abd'，计算比特差异率）")
        print("=" * 80)

        # 定义原始输入和修改后的输入（仅最后一位不同）
        original_input = "abc"
        modified_input = "abd"

        # 计算自研SM3哈希值
        original_hash = SM3.compute_hash(original_input)
        modified_hash = SM3.compute_hash(modified_input)

        # 调用OpenSSL获取哈希值，用于验证
        original_openssl_hash = SM3Tester._get_openssl_hash(original_input)
        modified_openssl_hash = SM3Tester._get_openssl_hash(modified_input)

        # 定义辅助函数：将十六进制哈希值转换为256位二进制字符串
        def hex_to_bin(hex_str):
            # 十六进制转二进制，去掉0b前缀，补前导0至256位
            bin_str = bin(int(hex_str, 16))[2:]
            return bin_str.zfill(256)

        # 转换为二进制字符串，计算比特差异数和差异率
        bin_original = hex_to_bin(original_hash)
        bin_modified = hex_to_bin(modified_hash)
        diff_count = sum(b1 != b2 for b1, b2 in zip(bin_original, bin_modified))
        diff_rate = (diff_count / 256) * 100

        # 格式化输出测试结果
        print(f"原始输入：{original_input}")
        print(f"自研哈希：{original_hash} | OpenSSL哈希：{original_openssl_hash}")
        print(f"修改后输入：{modified_input}")
        print(f"自研哈希：{modified_hash} | OpenSSL哈希：{modified_openssl_hash}")
        print(f"比特差异数：{diff_count}/256 | 差异率：{diff_rate:.1f}%")
        print(f"是否符合雪崩效应要求（≥50%）：{'是' if diff_rate >= 50 else '否'}")

    @staticmethod
    def test_collision_resistance(test_times: int = 10 ** 5):
        """
        抗碰撞测试：生成指定次数随机输入，检查哈希碰撞（修复相同输入误判问题）
        :param test_times: 随机输入测试次数，默认10万次
        """
        print("\n" + "=" * 80)
        print(f"开始抗碰撞测试（共执行{test_times}次随机输入）")
        print("=" * 80)

        hash_map = {}  # key: 哈希值，value: 对应的输入字符串
        collision_found = False
        collision_info = None

        for i in range(test_times):
            # 生成随机输入：长度10-128字节（减少重复概率），包含字母+数字
            random_length = random.randint(10, 128)
            random_str = ''.join(random.choices('abcdefghijklmnopqrstuvwxyz0123456789', k=random_length))
            # 计算自研SM3哈希值
            hash_val = SM3.compute_hash(random_str)

            if hash_val in hash_map:
                # 关键：只有当输入不同但哈希相同时，才是真正的碰撞
                if hash_map[hash_val] != random_str:
                    collision_found = True
                    collision_info = {
                        "input1": hash_map[hash_val],
                        "input2": random_str,
                        "hash_value": hash_val,
                        "occur_index": i + 1
                    }
                    break
                # 如果输入相同，跳过（不是碰撞）
                else:
                    continue
            # 存储哈希值和对应的输入
            hash_map[hash_val] = random_str

            # 每10000次输出进度
            if (i + 1) % 10000 == 0:
                print(f"已执行{i + 1}次测试，未发现碰撞")

        if collision_found:
            print(f"\n⚠️ 发现碰撞！在第{collision_info['occur_index']}次输入时：")
            print(f"输入1：{collision_info['input1']}")
            print(f"输入2：{collision_info['input2']}")
            print(f"哈希值：{collision_info['hash_value']}")
        else:
            print(f"\n✅ 完成{test_times}次随机输入测试，未发现任何碰撞")

    @staticmethod
    def test_performance(test_sizes_mb: list = None):
        """
        性能测试：对比自研SM3与OpenSSL的耗时和吞吐量
        :param test_sizes_mb: 测试数据大小列表（单位：MB），默认[1,5,10]
        :return: 测试结果字典
        """
        # 处理默认参数（避免可变类型作为默认值）
        if test_sizes_mb is None:
            test_sizes_mb = [1, 5, 10]

        print("\n" + "=" * 80)
        print("开始性能测试（对比自研SM3与OpenSSL的耗时和吞吐量）")
        print("=" * 80)

        # 初始化测试结果存储字典
        test_results = {
            "size_mb": [],
            "self_time_ms": [],
            "openssl_time_ms": [],
            "self_throughput": [],
            "openssl_throughput": []
        }

        # 遍历每个数据大小，执行性能测试
        for size in test_sizes_mb:
            # 生成size MB的随机字节数据
            size_bytes = size * 1024 * 1024
            random_data = os.urandom(size_bytes)  # 更高效的随机字节生成

            # 测试自研SM3耗时：执行5次取平均值，减少系统误差
            self_time_list = []
            for _ in range(5):
                start = time.perf_counter()
                SM3.compute_hash(random_data)
                end = time.perf_counter()
                self_time_list.append((end - start) * 1000)  # 转换为毫秒
            self_avg_time = sum(self_time_list) / len(self_time_list)

            # 测试OpenSSL SM3耗时：执行5次取平均值
            openssl_time_list = []
            for _ in range(5):
                start = time.perf_counter()
                SM3Tester._get_openssl_hash(random_data)
                end = time.perf_counter()
                openssl_time_list.append((end - start) * 1000)
            openssl_avg_time = sum(openssl_time_list) / len(openssl_time_list)

            # 计算吞吐量：MB/s = 数据大小(MB) / 耗时(s)
            self_throughput = size / (self_avg_time / 1000)
            openssl_throughput = size / (openssl_avg_time / 1000)

            # 存储测试结果（保留2位小数）
            test_results["size_mb"].append(size)
            test_results["self_time_ms"].append(round(self_avg_time, 2))
            test_results["openssl_time_ms"].append(round(openssl_avg_time, 2))
            test_results["self_throughput"].append(round(self_throughput, 2))
            test_results["openssl_throughput"].append(round(openssl_throughput, 2))

            # 格式化输出当前数据大小的测试结果
            print(f"\n数据大小：{size} MB")
            print(f"自研SM3平均耗时：{self_avg_time:.2f} ms | 吞吐量：{self_throughput:.2f} MB/s")
            print(f"OpenSSL SM3平均耗时：{openssl_avg_time:.2f} ms | 吞吐量：{openssl_throughput:.2f} MB/s")

        # 绘制性能对比柱状图并保存
        SM3Tester._plot_performance(test_results)

        return test_results

    @staticmethod
    def _plot_performance(test_results):
        """
        绘制性能对比柱状图（耗时对比+吞吐量对比）
        :param test_results: 性能测试结果字典
        """
        # 获取数据大小列表，作为X轴刻度
        sizes = test_results["size_mb"]
        x_axis = range(len(sizes))
        bar_width = 0.35  # 柱状图宽度

        # 绘制图1：处理耗时对比（ms）
        plt.figure(figsize=(10, 5))
        # 绘制自研SM3耗时柱
        plt.bar([i - bar_width / 2 for i in x_axis], test_results["self_time_ms"], bar_width, label="自研SM3",
                color='skyblue')
        # 绘制OpenSSL SM3耗时柱
        plt.bar([i + bar_width / 2 for i in x_axis], test_results["openssl_time_ms"], bar_width, label="OpenSSL SM3",
                color='orange')
        # 设置坐标轴标签和标题
        plt.xlabel("数据大小（MB）")
        plt.ylabel("平均处理耗时（ms）")
        plt.title("SM3算法处理耗时对比")
        plt.xticks(x_axis, sizes)  # X轴刻度替换为数据大小
        plt.legend()  # 显示图例
        plt.grid(axis='y', linestyle='--', alpha=0.7)  # 添加水平网格线
        plt.savefig("sm3_time_comparison.png", dpi=300, bbox_inches='tight')  # 保存图片
        plt.show()

        # 绘制图2：吞吐量对比（MB/s）
        plt.figure(figsize=(10, 5))
        # 绘制自研SM3吞吐量柱
        plt.bar([i - bar_width / 2 for i in x_axis], test_results["self_throughput"], bar_width, label="自研SM3",
                color='skyblue')
        # 绘制OpenSSL SM3吞吐量柱
        plt.bar([i + bar_width / 2 for i in x_axis], test_results["openssl_throughput"], bar_width, label="OpenSSL SM3",
                color='orange')
        # 设置坐标轴标签和标题
        plt.xlabel("数据大小（MB）")
        plt.ylabel("吞吐量（MB/s）")
        plt.title("SM3算法吞吐量对比")
        plt.xticks(x_axis, sizes)
        plt.legend()
        plt.grid(axis='y', linestyle='--', alpha=0.7)
        plt.savefig("sm3_throughput_comparison.png", dpi=300, bbox_inches='tight')  # 保存图片
        plt.show()

    @staticmethod
    def run_all_tests():
        """执行所有测试用例：雪崩效应、抗碰撞、性能测试"""
        SM3Tester.test_avalanche_effect()
        SM3Tester.test_collision_resistance(test_times=10 ** 5)
        SM3Tester.test_performance()


# ------------------------------ 互动模式与主函数 ------------------------------
def interactive_mode():
    """互动模式：引导用户输入，支持字符串/文件哈希计算、测试、编码切换"""
    print("=" * 60)
    print("          SM3哈希计算器（符合国密GM/T 0004-2012标准）          ")
    print("=" * 60)
    print("操作说明：")
    print("  1. 输入字符串（直接回车即为空字符串）")
    print("  2. 输入 ':file 路径' 计算文件哈希（例：:file test.txt）")
    print("  3. 输入 ':exit' 退出程序")
    print("  4. 输入 ':test' 运行所有测试用例")
    print("  5. 支持切换编码（默认UTF-8，输入 ':gbk' 切换）")
    print("=" * 60)

    current_encoding = 'utf-8'  # 初始化当前编码为UTF-8
    while True:
        # 提示用户输入，获取并去除首尾空格
        user_input = input(f"\n[编码：{current_encoding}] 请输入内容：").strip()

        # 处理命令前缀（以:开头的为命令）
        if user_input.startswith(':'):
            cmd = user_input[1:].lower()  # 提取命令并转为小写
            if cmd == 'exit':
                print("程序已退出！")
                break  # 退出循环，结束程序
            elif cmd == 'gbk':
                current_encoding = 'gbk'
                print("已切换编码为GBK")
            elif cmd == 'utf8':
                current_encoding = 'utf-8'
                print("已切换编码为UTF-8")
            elif cmd == 'test':
                SM3Tester.run_all_tests()  # 运行所有测试用例
            elif cmd.startswith('file '):
                # 提取文件路径，计算文件哈希
                file_path = cmd.split(' ', 1)[1]
                try:
                    result = SM3.hash_file(file_path)
                    print(f"\n文件 '{file_path}' 的SM3哈希：{result}")
                except Exception as e:
                    print(f"错误：{e}")
            else:
                print("未知命令！支持：:exit/:gbk/:utf8/:file 路径/:test")
            continue  # 处理完命令，进入下一次循环

        # 处理普通字符串输入，计算哈希值
        try:
            result = SM3.compute_hash(user_input, encoding=current_encoding)
            print(f"\n输入内容：{'[空字符串]' if not user_input else user_input}")
            print(f"SM3哈希值：{result}")
        except Exception as e:
            print(f"计算失败：{e}")


def main():
    """主函数：支持命令行参数和互动模式"""
    # 创建命令行参数解析器
    parser = argparse.ArgumentParser(description="SM3哈希工具（符合国密GM/T 0004-2012标准）")
    # 添加互斥参数组（字符串/文件/测试只能选其一）
    group = parser.add_mutually_exclusive_group(required=False)
    group.add_argument('-s', '--string', help="输入字符串（例：-s 'abc'）")
    group.add_argument('-f', '--file', help="输入文件路径（例：-f test.txt）")
    group.add_argument('-t', '--test', action='store_true', help="运行所有测试用例")
    # 添加编码参数
    parser.add_argument('-e', '--encoding', default='utf-8', help="字符串编码（默认utf-8）")

    # 解析命令行参数
    args = parser.parse_args()

    # 处理命令行参数逻辑
    if args.string or args.file:
        # 计算字符串或文件哈希
        try:
            if args.string:
                result = SM3.compute_hash(args.string, args.encoding)
                print(f"SM3哈希值: {result}")
            elif args.file:
                result = SM3.hash_file(args.file)
                print(f"文件'{args.file}'的SM3哈希值: {result}")
        except Exception as e:
            print(f"错误：{e}")
    elif args.test:
        # 运行所有测试用例
        SM3Tester.run_all_tests()
    else:
        # 无参数时启动互动模式
        interactive_mode()


if __name__ == "__main__":
    main()