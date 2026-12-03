"""
합성 경로 반응식 그림 생성 (화합물 번호 라벨 포함)

각 구조 아래에 굵은 화합물 번호만 표기한다. 화합물명은 그림에 넣지 않고
보고서 본문의 화합물표에서 번호로 연결한다. (이름 환각 방지, 그림 높이 고정)

번호는 반응 SMILES 등장 순서대로 canonical SMILES 기준으로 자동 부여되므로
물질이 바뀌어도 그대로 재현된다.

사용:
    python -I draw_scheme.py --out figures
"""
import argparse, io, os, json
from rdkit import Chem
from rdkit.Chem.Draw import rdMolDraw2D
from PIL import Image, ImageDraw, ImageFont

SS           = 3             # 수퍼샘플 배율. 크게 그린 뒤 목표 크기로 줄여 선명도를 지킨다
CANVAS       = (640*SS, 520*SS)  # 분자를 그릴 넉넉한 임시 캔버스 (그린 뒤 여백을 잘라낸다)
BOND_LEN     = 26*SS         # 모든 구조의 결합 길이를 고정한다. 분자마다 크기가 달라지는 것을 막는다
GAP          = 16*SS         # 잘라낸 구조 둘레에 남길 여백
LABEL_H      = 34*SS         # 번호 라벨 띠 높이
PLUS_W       = 46*SS         # '+' 칸 폭
ARROW_W      = 130*SS        # 화살표 칸 폭
PAD          = 14*SS         # 바깥 여백. 0이면 가장자리 원자가 잘린다
BG           = (255, 255, 255)
FG           = (0, 0, 0)


def _font(size, bold=True):
    cands = [
        "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf" if bold
        else "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
        "C:/Windows/Fonts/arialbd.ttf" if bold else "C:/Windows/Fonts/arial.ttf",
        "/Library/Fonts/Arial Bold.ttf" if bold else "/Library/Fonts/Arial.ttf",
    ]
    for c in cands:
        if os.path.exists(c):
            return ImageFont.truetype(c, size)
    return ImageFont.load_default()


class Registry:
    """canonical SMILES -> 화합물 번호. 등장 순서대로 1부터."""
    def __init__(self):
        self.map = {}
    def num(self, smiles):
        m = Chem.MolFromSmiles(smiles)
        if m is None:
            raise ValueError("SMILES 파싱 실패: %s" % smiles)
        key = Chem.MolToSmiles(m)
        if key not in self.map:
            self.map[key] = len(self.map) + 1
        return self.map[key], m
    def table(self):
        return [{"번호": n, "SMILES": s} for s, n in sorted(self.map.items(), key=lambda kv: kv[1])]


def trim(img):
    """흰 여백을 잘라낸다. 결합 길이를 고정했으므로 잘라낸 뒤에도 구조 간 비율이 유지된다."""
    from PIL import ImageChops
    bg = Image.new("RGB", img.size, BG)
    bb = ImageChops.difference(img, bg).convert("L").point(lambda v: 255 if v > 8 else 0).getbbox()
    return img.crop(bb) if bb else img


def mol_png(mol, w=CANVAS[0], h=CANVAS[1]):
    d = rdMolDraw2D.MolDraw2DCairo(w, h)
    o = d.drawOptions()
    o.clearBackground = True
    o.bondLineWidth = 2 * SS
    # padding을 주지 않으면 NH2, Cl 같은 가장자리 원자 라벨이 캔버스 밖으로 잘린다
    o.padding = 0.08
    o.fixedBondLength = BOND_LEN   # 구조 간 크기를 통일한다
    o.minFontSize = 13 * SS
    o.maxFontSize = 15 * SS
    rdMolDraw2D.PrepareAndDrawMolecule(d, mol)
    d.FinishDrawing()
    return trim(Image.open(io.BytesIO(d.GetDrawingText())).convert("RGB"))


def cell(mol, label, band_h):
    """분자(여백 제거됨) + 아래 굵은 번호. band_h는 모든 칸이 공유하는 높이."""
    m = mol_png(mol)
    w = m.width + GAP * 2
    img = Image.new("RGB", (w, band_h), BG)
    img.paste(m, (GAP, (band_h - LABEL_H - m.height) // 2))
    dr = ImageDraw.Draw(img)
    f = _font(26 * SS, bold=True)
    t = str(label)
    bb = dr.textbbox((0, 0), t, font=f)
    dr.text(((w - (bb[2] - bb[0])) // 2, band_h - LABEL_H), t, font=f, fill=FG)
    return img


def glyph(ch, w, h):
    img = Image.new("RGB", (w, h), BG)
    dr = ImageDraw.Draw(img)
    f = _font(30 * SS, bold=False)
    bb = dr.textbbox((0, 0), ch, font=f)
    dr.text(((w - (bb[2] - bb[0])) // 2, (h - LABEL_H - (bb[3] - bb[1])) // 2), ch, font=f, fill=FG)
    return img


def arrow(w, h, top="", bottom=""):
    """오른쪽 화살표. top/bottom은 ASCII만 (한글 폰트 의존 회피)."""
    img = Image.new("RGB", (w, h), BG)
    dr = ImageDraw.Draw(img)
    y = (h - LABEL_H) // 2
    dr.line([(8 * SS, y), (w - 14 * SS, y)], fill=FG, width=2 * SS)
    dr.polygon([(w - 14 * SS, y - 6 * SS), (w - 14 * SS, y + 6 * SS), (w - 4 * SS, y)], fill=FG)
    f = _font(14 * SS, bold=False)
    for txt, dy in ((top, -22 * SS), (bottom, 7 * SS)):
        if txt:
            bb = dr.textbbox((0, 0), txt, font=f)
            dr.text(((w - (bb[2] - bb[0])) // 2, y + dy), txt, font=f, fill=FG)
    return img


def draw_step(rxn_smiles, reg, cond_top="", cond_bottom=""):
    left, right = rxn_smiles.split(">>")
    reactants = [s for s in left.split(".") if s]
    products  = [s for s in right.split(".") if s]

    # 번호를 먼저 부여한 뒤 번호 오름차순으로 배치한다.
    # 앞 단계에서 나온 중간체가 왼쪽에 와서 경로가 순서대로 읽힌다.
    rs = sorted([reg.num(s) for s in reactants], key=lambda t: t[0])
    ps = sorted([reg.num(s) for s in products],  key=lambda t: t[0])

    # 모든 칸이 공유할 높이 = 가장 큰 구조 높이 + 번호 띠
    tallest = max(mol_png(m).height for _, m in rs + ps)
    band_h = tallest + LABEL_H + GAP * 2

    parts = []
    for i, (n, m) in enumerate(rs):
        if i:
            parts.append(glyph("+", PLUS_W, band_h))
        parts.append(cell(m, n, band_h))
    parts.append(arrow(ARROW_W, band_h, cond_top, cond_bottom))
    for i, (n, m) in enumerate(ps):
        if i:
            parts.append(glyph("+", PLUS_W, band_h))
        parts.append(cell(m, n, band_h))

    W = sum(p.width for p in parts) + PAD * 2
    H = band_h + PAD * 2
    out = Image.new("RGB", (W, H), BG)
    x = PAD
    for p in parts:
        out.paste(p, (x, PAD))
        x += p.width
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", help="단계 JSON 파일 (없으면 내장 이마티닙 경로)")
    ap.add_argument("--out", default="figures")
    ap.add_argument("--width-cm", type=float, default=14.0,
                    dest="width_cm", help="그림의 목표 가로 폭 (cm). 기본 14")
    ap.add_argument("--dpi", type=int, default=300)
    a = ap.parse_args()

    if a.steps:
        steps = json.load(open(a.steps, encoding="utf-8"))
    else:
        steps = [
            {"step": 1,
             "rxn_smiles": "Cc1ccc(N)cc1N.COC(=O)c1ccc(CN2CCN(C)CC2)cc1>>Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1N",
             "cond_top": "MeOH", "cond_bottom": "48 C"},
            {"step": 2,
             "rxn_smiles": "Clc1nccc(-c2cccnc2)n1.Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1N>>Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1",
             "cond_top": "i-PrOH, HCl", "cond_bottom": "80 C"},
        ]

    os.makedirs(a.out, exist_ok=True)
    reg = Registry()
    for s in steps:
        img = draw_step(s["rxn_smiles"], reg, s.get("cond_top", ""), s.get("cond_bottom", ""))
        # 목표 물리 폭(cm)에 맞춰 축소한다. 픽셀을 줄이는 게 아니라
        # 크게 그린 것을 줄이는 것이므로 선이 뭉개지지 않는다.
        target_px = int(round(a.width_cm / 2.54 * a.dpi))
        if img.width != target_px:
            h = int(round(img.height * target_px / img.width))
            img = img.resize((target_px, h), Image.LANCZOS)
        p = os.path.join(a.out, "step_reaction_%02d.png" % s["step"])
        img.save(p, dpi=(a.dpi, a.dpi))
        print("생성: %s  (%dx%d px = %.1f x %.1f cm @ %d dpi)"
              % (p, img.width, img.height, img.width / a.dpi * 2.54,
                 img.height / a.dpi * 2.54, a.dpi))

    tp = os.path.join(a.out, "compound_numbers.json")
    json.dump(reg.table(), open(tp, "w", encoding="utf-8"), ensure_ascii=False, indent=2)
    print("화합물 번호표: %s" % tp)
    for r in reg.table():
        print("  %s  %s" % (r["번호"], r["SMILES"]))


if __name__ == "__main__":
    main()
