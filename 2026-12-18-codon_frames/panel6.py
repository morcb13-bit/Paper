# 06 の表紙：絵の枠の中（下の段）の地の色だけをテーマカラー（青）に置き換える。図の色・線は残す（地の色に近い画素ほど強く置き換える）
from PIL import Image
import numpy as np, colorsys, sys
src, out = sys.argv[1], sys.argv[2]
im = np.array(Image.open(src).convert('RGB')).astype(float)
bg = im[330, 300].copy()
x0, x1, y0, y1 = 45, 455, 429, 683          # 枠の線の内側
H, W = y1 - y0 + 1, x1 - x0 + 1
yy, xx = np.mgrid[0:H, 0:W]; t = (yy / H)[..., None]
# 06 のテーマカラー：青（物・金属・光）。一つの色で、上をやや明るく
TOP, BOT = np.array([214, 228, 242.]), np.array([178, 202, 228.])
grad = TOP + (BOT - TOP) * t
P = im[y0:y1 + 1, x0:x1 + 1]
d = np.abs(P - bg).sum(2, keepdims=True)
a = np.clip(1 - d / 60.0, 0, 1)              # 地の色にどれだけ近いか
im[y0:y1 + 1, x0:x1 + 1] = P + a * (grad - bg)
Image.fromarray(np.clip(im, 0, 255).astype(np.uint8)).save(out)
print('ok', bg)
