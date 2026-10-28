"""V5: macro left (single light-teal PLIC, mirrored) + rows = model, columns = 2B / 2A (same level, same plane),
micro insets bottom-left, prediction text."""
from PIL import Image, ImageDraw, ImageFont, ImageOps
import numpy as np, sys, json
P = 'panels/'
macro_name = sys.argv[1] if len(sys.argv) > 1 else 'Fig1_macro_cam_lateral.png'
font = ImageFont.truetype(r'<FONT_DIR>\arial.ttf', 30)
fontB = ImageFont.truetype(r'<FONT_DIR>\arialbd.ttf', 44)
fontS = ImageFont.truetype(r'<FONT_DIR>\arial.ttf', 26)
fontT = ImageFont.truetype(r'<FONT_DIR>\arial.ttf', 24)

def load(name, pad=12):
    im = Image.open(P + name).convert('RGB'); a = np.asarray(im).astype(int); bg = a[2, 2]
    mask = np.abs(a - bg).sum(2) > 18; ys, xs = np.where(mask)
    return im.crop((max(0, xs.min()-pad), max(0, ys.min()-pad), min(im.width, xs.max()+pad), min(im.height, ys.max()+pad)))
def fit(im, h): return im.resize((int(im.width * h / im.height), h), Image.LANCZOS)

PRED = json.load(open('panels/predictions_v6.json'))   # {"PAM_bad_2B": [p, lo, hi, obs, thr], ...}
H = 760; gap = 40; top = 130; left = 50
macro = fit(ImageOps.mirror(load(macro_name)), 2*H + 60)
cols = ['bad_1B', 'fav_1A']; rows = ['PAM', 'VTA']
meso = {('PAM', k): load(f'Fig1_efield_{k}_mirror.png') for k in cols}
meso.update({('VTA', k): load(f'Fig1_vta_{k}_mirror.png') for k in cols})
micro = {('PAM', k): load(f'Fig1_micro_pam_plic_{k}_mirror.png') for k in cols}
micro.update({('VTA', k): load(f'Fig1_micro_vta_border_{k}_mirror.png') for k in cols})
colt = {'bad_1B': 'Unfavourable: contact 1B, 3 mA', 'fav_1A': 'Favourable: contact 1A, 3 mA'}
rowt = {'PAM': 'Pathway activation model\n(E-field, diameter-weighted activation)', 'VTA': 'Volume of tissue activated\n(200 V/m isolevel)'}
panels = {k: fit(v, H) for k, v in meso.items()}
Wc = [max(panels[(r, c)].width for r in rows) for c in cols]
x0 = left + macro.width + gap
M = Image.new('RGB', (x0 + sum(Wc) + gap*2 + 560, top + 2*H + 60 + 40), 'white'); dr = ImageDraw.Draw(M)
M.paste(macro, (left, top)); dr.text((left, top - 60), 'Macro', font=font, fill='black'); dr.text((left, top - 4), 'a', font=fontB, fill='black')
x = x0
for i, c in enumerate(cols):
    dr.text((x, top - 60), colt[c], font=font, fill='black'); x += Wc[i] + gap
lab = 'bcde'; li = 0
for r, rn in enumerate(rows):
    y = top + r*(H + 60); x = x0
    for i, c in enumerate(cols):
        im = panels[(rn, c)]; M.paste(im, (x, y)); dr.text((x, y - 4), lab[li], font=fontB, fill='black'); li += 1
        ins = fit(micro[(rn, c)], int(H*0.30)); ix, iy = x + 10, y + im.height - ins.height - 10     # bottom-left
        M.paste(ins, (ix, iy)); dr.rectangle([ix-1, iy-1, ix+ins.width, iy+ins.height], outline=(60, 60, 60), width=2)
        p, lo, hi, obs, thr = PRED[f'{rn}_{c}']
        txt = f'P(motor contraction) = {p:.0f}% (95% CI {lo:.0f}-{hi:.0f})\nobserved: {obs} (threshold {thr:.2f} mA)'
        dr.multiline_text((x + 12, y + int(H*0.17)), txt, font=fontT, fill=(40, 40, 40), spacing=6)
        x += Wc[i] + gap
    dr.multiline_text((x + 10, y + H//2 - 40), rowt[rn], font=fontS, fill='black', spacing=8)
M.save('compile_V6_' + macro_name[11:-4] + '.png'); print('V5', M.size)
