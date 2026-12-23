# 云冰山照片复算

**我只发了一张截图，先问地点，后来才问拍摄时间。**

这份仓库留了三样东西给你。第一次发出的 PNG、随后用来核对的手机原片，还有推算时的代码和计算记录。

**[在线挪一格月亮](https://leeleegit.github.io/yunbing/)**　·　[下载全部文件](https://github.com/LeeLeeGit/yunbing/archive/refs/heads/main.zip)　·　[查原始计算记录](RECORDS.md)

[![第一次发出的截图，点击查看像素原件](screenshot.png)](screenshot.png)

## 先试哪一步？

- **不写代码**　点上面的在线实验，或下载解压后打开 `index.html`。滑杆只改变月心读数，截图始终不动。网页用已经算好的星历投影做局部插值。
- **快速复算**　在解压目录打开终端，运行下面的命令。Python 3.10 及以上即可，默认不联网，不需要第三方库。
- **从地形和星历开始**　继续往下看。可比较重新拟合机位和保留原机位两个结果。

```bash
python replay.py
python replay.py --dy 1 --verify
```

第一条只检查初始截图的文件摘要，从 `samples.json` 的交点、山影测线与局部投影采样继续。第二条将纵向读数下移 1 像素，计算完毕才打开 `IMG_6787.HEIC` 核对。也可以先把 HEIC 移出目录，只运行第一条。

## 重新计算地形和星历

建议使用 64 位 Python 3.12 和独立环境。安装本次测试的依赖后，完整运行一次。首次显式指定 `--download` 会从 NASA 下载约 33 MB 的 DE440s 星历并校验文件。已有星历时可用 `--kernel` 指定本地路径。

```bash
python -m pip install -r requirements.txt
python replay.py --full --download
python replay.py --full --verify
```

也可以运行 `python early.py` 复现视频里提到的第三行。为了看当时的粗查结果，这个小程序保留了它自己的月份筛选、范围和排序。

### 能够复现到哪一步？

1. 读取保留下来的风机匹配和山线评分分项，重新计算 8,086 个候选点的综合得分。首轮匹配把八台风机落在了六个不同位置。
2. 取当时已缩小范围的候选区域，按八台近景风机、山脊与道路约束重新优化相机，用远处五台的水平位置做局部核对。区域初筛已经用过远景组的整体方向。
3. 从初始截图的亮度变化重取山影边界，以 84 条测线从地形反推太阳方向。复算日月星历，筛选日期并寻找月心投影距离最小的时刻。
4. 分别报告新环境重新优化的机位结果，以及固定首期保存的相机参数时的结果。各平台的数值库会影响最后几位。程序在这两步结束后才会按需核对原片。

**范围说明**　复算会沿用首期选取的风机与山线点、月心读数、初始机位和山影搜索带。这些参数都是本图特有的。这里保留了区域筛选后的输入及当地高程窗口，没有打包全域地图、完整风机数据库、原始卫星瓦片和全部探索缓存。程序可复核本例，不能拿任意图片一键找遍全国。详细过程、候选日期和差值算法见 [RECORDS.md](RECORDS.md)。

## 文件怎么读？

| 文件 | 内容 |
|---|---|
| [screenshot.png](screenshot.png) | 最初发出的截图，1279 × 951，没有拍摄时间或 GPS 字段 |
| [IMG_6787.HEIC](IMG_6787.HEIC) | 4032 × 3024 手机原片，保留原始 EXIF。建议下载文件后检查 |
| [analysis-source.zip](analysis-source.zip) | 首期探索脚本、数值记录摘录和分开存放的补做实验。保留研究时的代码结构，本机截图路径已改为相对路径，底图脚本只保留坐标换算。部分脚本依赖未随仓库分发的大型外部数据，日常运行请用根目录脚本 |
| [replay.py](replay.py) | 标准库复算、月心偏移实验和 HEIC 核验入口 |
| [geometry.py](geometry.py) · [recompute.py](recompute.py) · [ephemeris.py](ephemeris.py) | 从原代码整理的地形投影、山影、相机与天文计算 |
| [samples.json](samples.json) · [terrain.npz](terrain.npz) | 采样表、候选评分分项、局部高程、观测值与相机参数 |
| [SHA256SUMS](SHA256SUMS) | 各文件的 SHA-256 摘要，方便检查下载完整性 |

<details><summary>看核对结果和适用条件</summary>

拍摄地在湖南蓝山云冰山一带。时间推算使用 2017 年 5 月至 2026 年 12 月 15 日的候选范围。手机时间按北京时间显示。首期保存的拟合时刻为 2021 年 1 月 3 日 09:25:55.996493，报出的整秒为 09:25:56，手机记录为 09:25:55.355。

**0.645 秒是这一次整秒答复和手机记录之间的差。** 当时估计的误差约为 ±1 分钟。月心读数、镜头与地形误差、大气折射和设备时钟都能改变结果。换一张照片，未必有这些条件。

</details>

## 数据出处与致谢

- 风电场时间参考[永州市生态环境局蓝山分局公开记录](https://www.lanshan.gov.cn/yzsthjlsfj/0300/202406/31d388c9bb9741da8d5f32d18c6dfd46.shtml)。2017 年 5 月为开工月，不能当作截图里每台风机的具体吊装时间。
- 风机与区域筛选参考 [Global Renewables Watch](https://github.com/microsoft/global-renewables-watch)、[COWTD](https://github.com/lisb20/COWTD)、[GonshoreWT2024](https://doi.org/10.5281/zenodo.18984175)、[© OpenStreetMap contributors](https://www.openstreetmap.org/copyright) 与 [Viewfinder Panoramas](https://viewfinderpanoramas.org/dem3.html)。
- 局部高程参考 [NASA SRTM](https://www.earthdata.nasa.gov/data/instruments/srtm)、[AWS Terrain Tiles](https://registry.opendata.aws/terrain-tiles/) 和 [Copernicus DEM GLO-30](https://dataspace.copernicus.eu/explore-data/data-collections/copernicus-contributing-missions/collections-description/COP-DEM)。局部裁切源自 N25E111 和 N25E112，混合高程用于山影复核。
- Produced using Copernicus WorldDEM-30 © DLR e.V. 2010–2014 and © Airbus Defence and Space GmbH 2014–2018 provided under COPERNICUS by the European Union and ESA; all rights reserved.
- 星历来自 [NASA/JPL DE440s](https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de440s.bsp)，计算使用 [Skyfield](https://rhodesmill.org/skyfield/)。早期粗查使用 [PyEphem](https://rhodesmill.org/pyephem/)。
- 截图和照片由拍摄者提供，供本例核验。第三方材料遵循各自的来源条款。
