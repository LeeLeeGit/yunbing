"""深度复算。以保留的区域候选、风机量测和局部地形为起点，重跑相机、山影和星历。
这条路径不使用 samples.json，不读结果表。原件由 replay.py 在计算完成后按需单独读取。
"""
import datetime
import hashlib
import math
import os
import ssl
import statistics
import urllib.request
from pathlib import Path

import numpy as np
import geometry as g
from replay import checked, SHOT, shortlist, daylight_match, when

KERNEL_SHA256 = 'c1c7feeab882263fc493a9d5a5b2ddd71b54826cdf65d8d17a76126b260a49f2'
URLS = ('https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de440s.bsp',
        'https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de440s.bsp')


def get_kernel(f, download):
    if not f.is_file() and download:
        for url in URLS:
            try:
                print('取星历', url, flush=True)
                with urllib.request.urlopen(url, context=ssl.create_default_context(), timeout=90) as r:
                    data = r.read(33_000_000)
                if hashlib.sha256(data).hexdigest() != KERNEL_SHA256:
                    raise ValueError('DE440s 文件摘要不符')
            except (ValueError, OSError) as exc:
                print('未取得可核验的星历', exc)
                continue
            with f.open('xb') as dst:
                dst.write(data)
            break
    if not f.is_file():
        raise FileNotFoundError('未找到 de440s.bsp，可加 --download 或用 --kernel 指定文件')
    if hashlib.sha256(f.read_bytes()).hexdigest() != KERNEL_SHA256:
        raise ValueError('现有星历和首期所用的文件不一致，不会覆盖它')
    return f.resolve()


def rank_check(inputs):
    # Recalculate fitpr.py's loss, using the best surviving fit components per viewpoint.
    tag, f, shift, hr, b, err, t4, roll0 = inputs['screen'].T
    scores = (err + .30*t4/41 + .7*((hr-431)/28.)**2 + 1.25*((b-roll0)/.019)**2
              + .36*((f-983.)/75.)**2 + .5*((shift-289.)/23.)**2)
    k = scores.argmin()
    print('复排 %d 个候选点，最佳编号 %d，方位 %.3f°，山线 RMS %.3f px' %
          (len(tag), tag[k], shift[k], err[k]**.5))
    row = inputs['first_match']
    ids = np.insert(row[4:].astype(int), 6, int(row[1]))
    print('首轮风机编号', ids, '不同点位', len(set(ids)))


def astrometry(ep, camera, dy, crossings, azm, elev):
    """用当时的固定星历观测点和本次传入的相机姿态，进行四步迭代。"""
    day, moon = shortlist(crossings)
    sel = np.asarray(moon)
    matches = [i for i, r in enumerate(sel) if daylight_match(r, azm, elev)]
    print('白天交点 %d → 月亮粗筛 %d → 日照复核 %d' % (len(day),len(moon),len(matches)))
    if len(matches) != 1:
        raise ValueError('日照复核没有给出唯一日期')
    x, y = 246.84, 207.55
    def fit(shift):
        ref = np.array([x, y+shift])
        def project(s):
            az, h = ep.obs(s, 3., 895., full=False)
            return np.column_stack(g.projectSun(az,h,camera))
        s = sel[:,0].copy()
        for _ in range(4):
            pos = project(s)
            rate = (project(s+1.,)-project(s-1.))*.5
            s += np.sum((ref-pos)*rate,axis=1) / np.sum(rate**2,axis=1)
        return s, np.linalg.norm(project(s)-ref,axis=1)
    seconds, errors = fit(0)
    k = matches[0]
    best = errors.argmin()
    for j in sorted({k,best}):
        print(when(seconds[j]).isoformat(), '月心偏差 %.6f px' % errors[j])
    return seconds[k], fit(dy)[0][k]


def run(dy, kernel, download):
    import ephemeris as ep
    ep.prepare(get_kernel(kernel, download))
    print('地形与星历复算 / 输入为截图、区域量测、候选评分分项及地形')
    rank_check(g.inputs)
    # Estimates from the original coarse regional solution. The metadata of the photo is never consulted.
    c = g.camera_pose(b0=g.inputs['first_pose'], spec=True, n=2)
    lon,lat = g.geo(*c[:2])
    print('局部重拟合机位 %.7f°N %.7f°E，镜头方向 %.6f°' % (lat,lon,c[3]))
    q = g.inputs['far_sites']
    far = g.proj(*q[:,:2].T,.7*q[:,2]+.3*q[:,3]+95.,c)
    print('远景 5 台平均水平偏差 %.4f px' % abs(far[:,0]-g.inputs['far_measured']).mean())
    obs = g.skyobs()
    az, alt, sd, _, _, lines = g.shadowangles(c,.65)
    k = sd.argmin()
    print('明暗线 %d 个点 → %d 条测线，太阳 %.2f° / %.5f°' %
          (len(obs[0]),lines.shape[1],az[k],alt[k]))
    print('重新扫描 DE440s，历元从 2015 年起，正式筛选从 2017 年 5 月起', flush=True)
    v = ep.scan()
    print('一、完全采用本机局部重拟合的姿态')
    fresh, moved = astrometry(ep,c,dy,v,az[k],alt[k])
    print('本机结果',when(fresh).isoformat(),'改变量 %+.5f 秒' % (moved-fresh))
    print('二、保持首期保存的相机姿态，复现当时的时间计算')
    before, after = astrometry(ep,g.C,dy,v,az[k],alt[k])
    print('两次结果相差 %.6f 秒' % abs(fresh-before))
    return before, after
