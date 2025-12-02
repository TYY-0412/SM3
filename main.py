def sm3_ftj(j, x, y, z):
    x, y, z = x & 0xFFFFFFFF, y & 0xFFFFFFFF, z & 0xFFFFFFFF
    if 0 <= j <= 15:
        return x ^ y ^ z
    else:
        return (x & y) | (x & z) | (y & z)


def sm3_gtj(j, x, y, z):
    x, y, z = x & 0xFFFFFFFF, y & 0xFFFFFFFF, z & 0xFFFFFFFF
    if 0 <= j <= 15:
        return x ^ y ^ z
    else:
        return (x & y) | (((~x) & 0xFFFFFFFF) & z)


def rotate_left(x, k):
    """严格32位循环左移，确保无符号"""
    x = x & 0xFFFFFFFF
    return ((x << k) | (x >> (32 - k))) & 0xFFFFFFFF


def sm3_p0(x):
    x = x & 0xFFFFFFFF
    return x ^ rotate_left(x, 9) ^ rotate_left(x, 17)  # 不复用，直接计算避免隐式错误


def sm3_p1(x):
    x = x & 0xFFFFFFFF
    return x ^ rotate_left(x, 15) ^ rotate_left(x, 23)  # 不复用，直接计算


def sm3_fill(message):
    if isinstance(message, str):
        message = message.encode('utf-8')
    length_bits = len(message) * 8
    message += b'\x80'
    while (len(message) * 8) % 512 != 448:
        message += b'\x00'
    message += length_bits.to_bytes(8, byteorder='big', signed=False)
    return message


def sm3_compress(iv, block):
    # 消息扩展（全小写变量）
    w = []
    for i in range(16):
        word = int.from_bytes(block[i * 4: (i + 1) * 4], byteorder='big', signed=False)
        w.append(word & 0xFFFFFFFF)  # 强制32位

    for i in range(16, 68):
        temp = (w[i - 16] ^ w[i - 9] ^ rotate_left(w[i - 3], 15)) & 0xFFFFFFFF
        p1_val = sm3_p1(temp)
        w_i = (p1_val ^ rotate_left(w[i - 13], 7) ^ w[i - 6]) & 0xFFFFFFFF
        w.append(w_i)

    w1 = [(w[i] ^ w[i + 4]) & 0xFFFFFFFF for i in range(64)]

    # 初始化寄存器（严格32位）
    a, b, c, d, e, f, g, h = [x & 0xFFFFFFFF for x in iv]
    t = [0x79CC4519] * 16 + [0x7A879D8A] * 48

    for j in range(64):
        # 分步计算SS1，每步截断
        a_rot12 = rotate_left(a, 12)
        t_rot = rotate_left(t[j], j % 32)
        ss1_inner = (a_rot12 + e + t_rot) & 0xFFFFFFFF  # 关键截断
        ss1 = rotate_left(ss1_inner, 7) & 0xFFFFFFFF

        ss2 = (ss1 ^ a_rot12) & 0xFFFFFFFF

        # 计算TT1和TT2，强制截断
        tt1 = (sm3_ftj(j, a, b, c) + d + ss2 + w1[j]) & 0xFFFFFFFF
        tt2 = (sm3_gtj(j, e, f, g) + h + ss1 + w[j]) & 0xFFFFFFFF  # 核心：tt2必须截断

        # 更新寄存器（逐个截断）
        d = c & 0xFFFFFFFF
        c = rotate_left(b, 9) & 0xFFFFFFFF
        b = a & 0xFFFFFFFF
        a = tt1 & 0xFFFFFFFF

        h = g & 0xFFFFFFFF
        g = rotate_left(f, 19) & 0xFFFFFFFF
        f = e & 0xFFFFFFFF
        e = sm3_p0(tt2) & 0xFFFFFFFF  # e的最终值必须截断

    # 异或后再次截断
    return [
        (a ^ iv[0]) & 0xFFFFFFFF,
        (b ^ iv[1]) & 0xFFFFFFFF,
        (c ^ iv[2]) & 0xFFFFFFFF,
        (d ^ iv[3]) & 0xFFFFFFFF,
        (e ^ iv[4]) & 0xFFFFFFFF,
        (f ^ iv[5]) & 0xFFFFFFFF,
        (g ^ iv[6]) & 0xFFFFFFFF,
        (h ^ iv[7]) & 0xFFFFFFFF,
    ]


def sm3_hash(message):
    iv = [
        0x7380166F, 0x4914B2B9, 0x172442D7, 0xDA8A0600,
        0xA96F30BC, 0x163138AA, 0xE38DEE4D, 0xB0FB0E4E
    ]
    filled_msg = sm3_fill(message)
    for i in range(0, len(filled_msg), 64):
        iv = sm3_compress(iv, filled_msg[i:i + 64])
    return ''.join(f"{x:08x}" for x in iv)


# 测试
if __name__ == "__main__":
    empty_res = sm3_hash(b'')
    empty_std = "1ab21d8355cfa17f8e61194831e81a8f22bec8c728fefb747ed035eb5082aa2b"
    print(f"空字符串: {'通过' if empty_res == empty_std else '失败'}")
    print(f"计算: {empty_res}")
    print(f"标准: {empty_std}\n")

    abc_res = sm3_hash(b"abc")
    abc_std = "66c7f0f462eeedd9d1f2d46bdc10e4e24167c4875cf2f7a2297da02b8f4ba8e0"
    print(f"'abc': {'通过' if abc_res == abc_std else '失败'}")
    print(f"计算: {abc_res}")
    print(f"标准: {abc_std}")