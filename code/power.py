"""この研究が **そもそもどのくらいの差なら見つけられたか** を出す。

なぜ要るか
  主結果は帰無である（167 判定可能、MH OR 1.91、95% CI 0.76-4.75、
  P = 0.1663）。CLAIMS.md の行 1 はこれを **C** と採点している。
  「この測定はどの代案を排除するか」の欄が **OR 4.75 より大きいものだけ**
  しか埋まらないからである。関連が無いことを示したわけではない。

  その欄を数字で埋める。コホートの人数と対照側の有病率を固定したとき、
  **80% の確率で有意になる最小の OR はいくらか**。これが埋まっていないと
  「差は無かった」と読まれる。

やらないこと（これが大事）
  **観測された効果量での検出力は計算しない。** 得られた推定値を入れて
  「検出力が低かったから有意でなかったのだ」と読むのは既知の誤り
  （observed power の誤用）で、信頼区間を言い換えただけになる。
  ここで出すのは **設計の量**、つまり「人数がこれだけなら、どれだけ
  大きい差なら捕まえられたか」である。真の OR はあらかじめ決めた
  格子の上を動かす。

置いている仮定（結果を見てから変えない）
  - 対照側の有病率は **4 コホートまとめた値** を全コホートに使う。
    各コホート自身の値を使わないのは、DE-CRC の対照が 0/9 で
    有病率 0 になり、どんな OR を掛けても 0 のままになるからである。
  - 各コホートの **人数は実際のもの** を使う（層別の構造を保つ）。
  - 検定・推定量・有意水準は主解析とまったく同じものを使う
    （analyse.py の meta() をそのまま import する。両者がずれないように）。
  - 2×2 表は analyse.py を走らせてその PRIMARY の出力から読む。
    **この script は表を一つも埋め込まない。**

使い方: python3 code/power.py [試行回数]
  network も作業ツリーも要らない。乱数の種は固定してある。
"""
import os
import random
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from analyse import meta  # noqa: E402  主解析とまったく同じ推定量を使う

ALPHA = 0.05          # 主解析と同じ
SEED = 20261202       # 固定。結果が再現できるように
GRID = (1.25, 1.5, 1.75, 2.0, 2.5, 3.0, 4.0, 5.0, 7.0, 10.0)
TARGETS = (0.80, 0.90)


def primary_tables():
    """analyse.py を走らせ、PRIMARY の 2×2 を読む。表は埋め込まない。"""
    out = subprocess.run([sys.executable, "-I", "-X", "utf8",
                          os.path.join(HERE, "analyse.py")],
                         capture_output=True, text=True, encoding="utf-8")
    if out.returncode != 0:
        raise SystemExit("analyse.py が失敗した:\n" + (out.stderr or "")[-2000:])
    lines = out.stdout.split("\n")
    try:
        i = next(n for n, l in enumerate(lines) if l.startswith("PRIMARY"))
    except StopIteration:
        raise SystemExit("analyse.py の出力に PRIMARY が無い")
    tbl = []
    for line in lines[i:]:
        if line.startswith("Mantel-Haenszel"):
            break
        m = re.match(r"^(\S+)\s+(\d+)/(\d+)\s+(\d+)/(\d+)\s", line)
        if m:
            coh, a, na, c, nc = (m.group(1), int(m.group(2)), int(m.group(3)),
                                 int(m.group(4)), int(m.group(5)))
            tbl.append((coh, a, na - a, c, nc - c))
    if not tbl:
        raise SystemExit("PRIMARY の 2×2 を読めなかった")
    return tbl


def significant(tbl):
    """主解析と同じ MH 検定。縮退した表は「有意でない」として数える。"""
    try:
        m = meta(tbl)
    except (ValueError, ZeroDivisionError):
        return False
    return bool(m) and m[3] < ALPHA


def power_at(tbl, p0, odds_ratio, nsim, rng):
    o1 = (p0 / (1 - p0)) * odds_ratio
    p1 = o1 / (1 + o1)
    hit = 0
    for _ in range(nsim):
        sim = []
        for coh, a, b, c, d in tbl:
            ncrc, nctl = a + b, c + d
            x = sum(1 for _ in range(ncrc) if rng.random() < p1)
            y = sum(1 for _ in range(nctl) if rng.random() < p0)
            sim.append((coh, x, ncrc - x, y, nctl - y))
        if significant(sim):
            hit += 1
    return hit / float(nsim)


def main():
    nsim = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
    tbl = primary_tables()
    rng = random.Random(SEED)

    ncrc = sum(a + b for _, a, b, _, _ in tbl)
    nctl = sum(c + d for _, _, _, c, d in tbl)
    pos_c = sum(c for _, _, _, c, _ in tbl)
    p0 = pos_c / float(nctl)

    print("この研究が見つけられた最小の差（設計の量。観測された効果での")
    print("検出力ではない）")
    print("=" * 70)
    print("主解析から読んだ 2×2:")
    for coh, a, b, c, d in tbl:
        print("   %-10s CRC %2d/%-3d   対照 %2d/%-3d" % (coh, a, a + b, c, c + d))
    print("   合計       CRC %2d/%-3d   対照 %2d/%-3d" % (
        sum(a for _, a, _, _, _ in tbl), ncrc, pos_c, nctl))
    print()
    print("対照側の有病率（4 コホートまとめ）= %d/%d = %.4f"
          % (pos_c, nctl, p0))
    print("試行 %d 回、乱数の種 %d、有意水準 %.2f（両側）、推定量は"
          % (nsim, SEED, ALPHA))
    print("analyse.py の Mantel-Haenszel をそのまま使用")
    print("")
    print("   %-8s %8s" % ("真の OR", "検出力"))
    curve = []
    for odds_ratio in GRID:
        pw = power_at(tbl, p0, odds_ratio, nsim, rng)
        curve.append((odds_ratio, pw))
        print("   %-8.2f %7.1f%%" % (odds_ratio, 100 * pw))

    # 文章に書く数字は配り物から検算できないといけないので、曲線を書き出す。
    # 乱数の種は固定なので、同じ試行回数なら同じ表が出る
    out = os.path.join(os.path.dirname(HERE), "data", "power_curve.tsv")
    with open(out, "w", encoding="utf-8", newline="") as fh:
        fh.write("# n_crc=%d n_control=%d control_prevalence=%.6f "
                 "nsim=%d seed=%d alpha=%.2f\n"
                 % (ncrc, nctl, p0, nsim, SEED, ALPHA))
        fh.write("true_odds_ratio\tpower\n")
        for odds_ratio, pw in curve:
            fh.write("%.2f\t%.4f\n" % (odds_ratio, pw))
    print()
    print("書いた: %s" % out)

    print()
    for want in TARGETS:
        lo = hi = None
        for i in range(len(curve) - 1):
            if curve[i][1] < want <= curve[i + 1][1]:
                lo, hi = curve[i], curve[i + 1]
                break
        if lo is None:
            if curve[-1][1] < want:
                print("検出力 %.0f%% に達する OR は格子の上端 %.0f までに無い"
                      % (100 * want, GRID[-1]))
            else:
                print("検出力 %.0f%% は格子の下端 %.2f で既に超えている"
                      % (100 * want, GRID[0]))
            continue
        # 検出力は OR について単調なので、2 点間を線形に内挿する
        frac = (want - lo[1]) / (hi[1] - lo[1])
        mde = lo[0] + frac * (hi[0] - lo[0])
        print("**検出力 %.0f%% になる最小の OR は約 %.1f**"
              % (100 * want, mde))

    print()
    print("読み方")
    print("  この人数では、上の表より小さい差は捕まえられない。主結果が")
    print("  有意でないことは **関連が無いことを意味しない**。")
    print("  95% CI 0.76-4.75 が示しているのと同じことを、設計側から見た")
    print("  数字である。CLAIMS.md の行 1 が C なのはこのため。")


if __name__ == "__main__":
    main()
