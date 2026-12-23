"""云冰山单图复算。无第三方依赖，默认仅从摄影测量的中间结果继续。
python replay.py
python replay.py --dy 1
python replay.py --verify
python replay.py --full     # 另见 README，需科学计算环境与 DE440s
"""
import argparse
import datetime as dt
import hashlib
import json
import math
from pathlib import Path
import statistics
import struct

ROOT = Path(__file__).resolve().parent
EPOCH = dt.datetime(2015, 1, 1, tzinfo=dt.timezone(dt.timedelta(hours=8)))
SHOT = '9549273a57613dad80f2c5cf508df0fbe9590ab24ed18c412b2d20483c39429e'
ORIGINAL = '56faa388366a216db353b84b33ef101c8836bd4ed8750b88a4ea9c5be9c18972'


def checked(name, digest):
    data = (ROOT / name).read_bytes()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(name + ' 与留存文件不一致，请下载仓库内的原始文件')
    return data


def when(seconds):
    return EPOCH + dt.timedelta(seconds=float(seconds))


def shortlist(crossings):
    # 每条为一次西降至试算高度的交点，首轮表和这一次正式扫描的范围不同。
    start = (dt.datetime(2017, 5, 1, tzinfo=EPOCH.tzinfo) - EPOCH).total_seconds()
    day = [r for r in crossings if r[0] >= start and r[4] > 0]
    moon = [r for r in day if abs(r[1] - 281.68) < .45 and r[5] > .5]
    return day, moon


def daylight_match(row, az, alt):
    # 与当时的粗筛一致，山影给出的角度先取到整度和半度。
    return abs(row[3]-round(az)) < 5 and abs(row[4]-round(2*alt)*.5) < 3


def project_from_table(path, offset):
    """相邻半秒之间做三点局部插值，独立于相册或核验文件。"""
    x = (offset + 95) * 2
    if not 0 <= x <= len(path)-1:
        raise ValueError('超出局部轨迹，请使用 --full')
    i = min(len(path)-2, max(1, round(x)))
    a, b, c = path[i-1:i+2]
    u = x - i
    return tuple(b[j] + .5*u*(c[j]-a[j]+u*(c[j]+a[j]-2*b[j])) for j in (0, 1))


def nearest(project, centre):
    """四次沿轨迹的切线投影。速度用相邻 ±1 秒中心差分。"""
    t = 0.
    for _ in range(4):
        pos = project(t)
        v = [(e-b)*.5 for e, b in zip(project(t+1), project(t-1))]
        t += sum((r-p)*k for r, p, k in zip(centre, pos, v)) / sum(k*k for k in v)
    return t, math.dist(project(t), centre)


def run_table(dy):
    data = json.loads((ROOT/'samples.json').read_text(encoding='utf8'))
    ids = data['first']
    print('离线档 / 读取采样，不重新测量图像')
    print('首轮点号', ids, '→', len(set(ids)), '个不同位置')
    dv = [abs(s-t) for s, t in zip(data['seen_x'], data['far_x'])]
    print('远景五台平均水平偏差 %.3f px' % statistics.mean(dv))
    lines = data['shadow']
    k = min(range(len(lines)), key=lambda j: statistics.pstdev(lines[j]))
    az, alt = 85+k*.25, statistics.median(lines[k])
    print('山影测线 %d，太阳约 %.2f° / %.3f°' % (len(lines[k]), az, alt))
    day, moon = shortlist(data['crossings'])
    print('白天交点', len(day), '→ 月亮粗筛', len(moon))
    if len(moon) != len(data['paths']):
        raise ValueError('轨迹与候选表不一致')
    cx, cy = data['centre']
    results = []
    for row, path in zip(moon, data['paths']):
        def at(offset):
            return project_from_table(path, offset)
        delta, r = nearest(at, (cx, cy))
        ok = daylight_match(row, az, alt)
        print('%s  月心偏差 %6.3f px   初筛太阳 %6.2f° %6.2f°%s' %
              (when(row[0]).date(), r, row[3], row[4], '  ← 通过' if ok else ''))
        if ok:
            shifted, _ = nearest(at, (cx, cy+dy))
            results.append((row[0]+delta, row[0]+shifted))
    if len(results) != 1:
        raise ValueError('日期没有唯一确定')
    return results[0]


def read_original():
    """只支持随仓库提供的这一份 HEIC。先核对文件摘要，再解析其中的 TIFF/Exif。"""
    data = checked('IMG_6787.HEIC', ORIGINAL)
    root = data.index(b'MM\x00*', data.index(b'Exif\x00\x00'))
    def u(fmt, at):
        return struct.unpack_from('>'+fmt, data, root+at)[0]
    def directory(at):
        out = {}
        for i in range(u('H', at)):
            j = at + 2 + 12*i
            kind, count = u('H', j+2), u('I', j+4)
            n = count * {1:1, 2:1, 3:2, 4:4, 5:8}.get(kind, 1)
            off = j+8 if n <= 4 else u('I', j+8)
            out[u('H', j)] = (off, count)
        return out
    def string(ref):
        k, l = ref
        return data[root+k:root+k+l].rstrip(b'\0').decode('ascii')
    top = directory(u('I', 4))
    ex = directory(u('I', top[34665][0]))
    stamp, sub, zone = [string(ex[k]) for k in (36867, 37521, 36881)]
    recorded = dt.datetime.strptime(stamp+'.'+sub+zone, '%Y:%m:%d %H:%M:%S.%f%z')
    gps = directory(u('I', top[34853][0]))
    def rational(off):
        return u('I', off)/u('I', off+4)
    def angle(i):
        return sum(rational(gps[i][0]+8*j)/60**j for j in range(3))
    lat = angle(2) * (-1 if string(gps[1])=='S' else 1)
    lon = angle(4) * (-1 if string(gps[3])=='W' else 1)
    print('原片', stamp, '亚秒', sub, '时区', zone)
    print('GPS %.7f, %.7f  设备报告水平误差 %.1f m' % (lat, lon, rational(gps[31][0])))
    return recorded


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--dy', type=float, default=1., help='读数纵向改变量，向下为正，单位像素')
    p.add_argument('--verify', action='store_true', help='推算完毕后读取原件核对')
    p.add_argument('--full', action='store_true', help='重做局部拟合、山影测量和星历扫描')
    p.add_argument('--kernel', type=Path, default=ROOT/'de440s.bsp', help='本地 DE440s 文件')
    p.add_argument('--download', action='store_true', help='缺少 DE440s 时从 NASA 下载并核对')
    args = p.parse_args()
    if not -2 <= args.dy <= 2:
        p.error('本实验范围为 -2 到 +2 像素')
    checked('screenshot.png', SHOT)
    if args.full:
        from recompute import run
        base, moved = run(args.dy, args.kernel, args.download)
    else:
        base, moved = run_table(args.dy)
    fitted = when(base)
    answer = when(round(float(base)))
    print('拟合时刻（北京时间）', fitted.isoformat(' ', timespec='microseconds'))
    print('取到整秒', answer.isoformat(' ', timespec='seconds'))
    print('月心纵坐标 %+.2f 像素  %s  改变 %+.4f 秒' %
          (args.dy, when(moved).strftime('%H:%M:%S.%f'), moved-base))
    if args.verify:
        recorded = read_original()
        print('整秒答复 - 原片记录 = %+.3f 秒' % (answer-recorded).total_seconds())
        print('连续拟合 - 原片记录 = %+.6f 秒' % (fitted-recorded).total_seconds())
    else:
        print('未读取 HEIC。需要核对时请加 --verify。')
    print('当时给出的估计范围约 ±1 分钟，单张照片的差值不能外推。')


if __name__ == '__main__':
    main()
