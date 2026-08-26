#!/usr/bin/env python3

from pathlib import Path
from PIL import Image, ImageDraw, ImageFont

root = Path.cwd()
items = [
    (
        "A  Nicolle 2019",
        "bright blue-white-red",
        root / "figures/gate23/publication_v3/G23_F05_perturbation_activity_heatmap_highend_main.png",
    ),
    (
        "B  Quan 2026",
        "navy-off-white-burgundy",
        root / "figures/gate23/publication_v4/G23_F05_perturbation_activity_heatmap_uan_RdBu_main.png",
    ),
    (
        "C  Nature Cancer sarcoma 2024",
        "blue-near-black-yellow (selected)",
        root / "figures/gate23/publication_v5/G23_F05_perturbation_activity_heatmap_NatureCancer_sarcoma_main.png",
    ),
]

target_w = 1050
header_h = 120
gap = 28
panels = []
for title, subtitle, path in items:
    image = Image.open(path).convert("RGB")
    target_h = round(image.height * target_w / image.width)
    image = image.resize((target_w, target_h), Image.Resampling.LANCZOS)
    panels.append((title, subtitle, image))

font_candidates = [
    "/System/Library/Fonts/Helvetica.ttc",
    "/System/Library/Fonts/Supplemental/Arial.ttf",
]
font_path = next((p for p in font_candidates if Path(p).exists()), None)
title_font = ImageFont.truetype(font_path, 38) if font_path else ImageFont.load_default()
sub_font = ImageFont.truetype(font_path, 27) if font_path else ImageFont.load_default()

board_w = len(panels) * target_w + (len(panels) - 1) * gap
board_h = header_h + max(panel[2].height for panel in panels)
board = Image.new("RGB", (board_w, board_h), "white")
draw = ImageDraw.Draw(board)

x = 0
for title, subtitle, image in panels:
    draw.text((x + 12, 15), title, fill="black", font=title_font)
    draw.text((x + 12, 66), subtitle, fill=(70, 70, 70), font=sub_font)
    board.paste(image, (x, header_h))
    x += target_w + gap

out_dir = root / "figures/gate23/publication_v5"
out_dir.mkdir(parents=True, exist_ok=True)
board.save(out_dir / "G23_F05_palette_comparison_V3_V4_V5.png", dpi=(300, 300))

