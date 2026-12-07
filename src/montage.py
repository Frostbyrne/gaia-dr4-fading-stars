import sys, os, pandas as pd
from PIL import Image, ImageDraw
C = pd.read_csv(sys.argv[1]); tier = sys.argv[2]; pref = sys.argv[3]; XD = sys.argv[4] if len(sys.argv) > 4 else "data/xc"
ids = [s for s in C[C.tier == tier].sort_values("source_id").source_id if os.path.exists(f"{XD}/plots/{s}.png")]
for k in range(0, len(ids), 8):
    c = Image.new("RGB", (1300, 1560), "white")
    for j, s in enumerate(ids[k:k + 8]):
        im = Image.open(f"{XD}/plots/{s}.png").resize((650, 390)); c.paste(im, ((j % 2) * 650, (j // 2) * 390))
        ImageDraw.Draw(c).text(((j % 2) * 650 + 8, (j // 2) * 390 + 4), f"#{k+j}", fill="magenta")
    c.save(f"{pref}_{k//8}.png")
print(len(ids), "ids;", (len(ids) + 7) // 8, "pages")
open(pref + "_ids.txt", "w").write("\n".join(map(str, ids)))
