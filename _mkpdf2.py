#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""学业报告 markdown -> A4 PDF（纯 cairo，自带换行/上下标/表格/图片）"""
import re, sys, os
import cairo

W, H = 595.28, 841.89
ML, MR, MT, MB = 52, 48, 58, 56
TW = W - ML - MR

FAM = "Noto Serif CJK SC"
FAM_SANS = "Noto Sans CJK SC"

GREEK = {"Delta":"Δ","varphi":"φ","phi":"φ","Lambda":"Λ","lambda":"λ","pi":"π","eta":"η",
         "Xi":"Ξ","xi":"ξ","Omega":"Ω","omega":"ω","rho":"ρ","delta":"δ","sigma":"σ",
         "alpha":"α","beta":"β","gamma":"γ","mu":"μ","tau":"τ"}
SYM = {"approx":"≈","to":"→","in":"∈","propto":"∝","times":"×","sum":"Σ","int":"∫",
       "cdot":"·","pm":"±","leq":"≤","geq":"≥","neq":"≠","cos":"cos","sin":"sin",
       "sqrt":"√","ll":"≪","gg":"≫","mathrm":"","left":"","right":"","big":"","Big|":"|"}

def math_runs(s):
    """LaTeX -> [(text, style)]  style: None / 'sub' / 'sup'"""
    s = re.sub(r"\\(?:mathrm|text|rm|mathit)\{([^{}]*)\}", r"\1", s)
    s = re.sub(r"\\bar\{([^{}]*)\}", "\\1" + "\u0304", s)
    s = re.sub(r"\\sqrt\{([^{}]*)\}", "√\\1", s)
    s = re.sub(r"\\frac\{([^{}]*)\}\{([^{}]*)\}", r"\1/\2", s)
    # 命令 -> 符号（长命令优先）
    table = dict(GREEK); table.update(SYM)
    for k in sorted(table, key=len, reverse=True):
        s = s.replace("\\" + k, table[k])
    s = s.replace("\\,", " ").replace("\\;", " ").replace("\\!", "").replace("\\ ", " ")
    s = s.replace("\\", "")
    # 再切分上下标
    out, i = [], 0
    while i < len(s):
        c = s[i]
        if c in "^_" and i + 1 < len(s):
            tag = "sup" if c == "^" else "sub"
            if s[i + 1] == "{":
                j = s.find("}", i)
                if j < 0:
                    out.append((s[i + 1:], tag)); i = len(s); continue
                out.append((s[i + 2:j], tag)); i = j + 1; continue
            out.append((s[i + 1], tag)); i += 2; continue
        out.append((c, None)); i += 1
    res = []
    for t, tag in out:
        if not t:
            continue
        if t == " " and not res:
            continue
        if res and res[-1][1] == tag:
            res[-1] = (res[-1][0] + t, tag)
        else:
            res.append((t, tag))
    return res


def inline_runs(text):
    """markdown 行内 -> [(text, style)]"""
    runs = []
    pos = 0
    for m in re.finditer(r"\$([^$]+)\$", text):
        _plain(text[pos:m.start()], runs)
        runs.extend([(t, st) for t, st in math_runs(m.group(1)) if t])
        pos = m.end()
    _plain(text[pos:], runs)
    return runs


def _plain(s, runs):
    if not s:
        return
    parts = re.split(r"(\*\*[^*]+\*\*|(?<!\*)\*[^*]+\*(?!\*)|`[^`]+`)", s)
    for p in parts:
        if not p:
            continue
        if p.startswith("**") and p.endswith("**") and len(p) > 4:
            runs.append((p[2:-2], "b"))
        elif p.startswith("*") and p.endswith("*") and len(p) > 2:
            runs.append((p[1:-1], "i"))
        elif p.startswith("`") and p.endswith("`") and len(p) > 2:
            runs.append((p[1:-1], None))
        else:
            runs.append((p, None))

class PDF:
    def __init__(self, path):
        self.surf = cairo.PDFSurface(path, W, H)
        self.ctx = cairo.Context(self.surf)
        self.page = 0
        self.new_page()
    def new_page(self):
        if self.page:
            self.ctx.show_page()
        self.page += 1
        self.y = MT
    # ---- 文字度量 ----
    def _face(self, bold=False, italic=False, fam=FAM, size=10.5):
        c = self.ctx
        slant = cairo.FONT_SLANT_ITALIC if italic else cairo.FONT_SLANT_NORMAL
        weight = cairo.FONT_WEIGHT_BOLD if bold else cairo.FONT_WEIGHT_NORMAL
        c.select_font_face(fam, slant, weight)
        c.set_font_size(size)
    def _w(self, s, size, bold=False, italic=False):
        self._face(bold, italic, FAM, size)
        return self.ctx.text_extents(s)[4]
    def _h(self, size):
        return size * 1.62
    # ---- 断行 ----
    def wrap(self, runs, width, size, bold=False, italic=False):
        """返回 lines: [ [(text, style, w), ...] ]"""
        runs = [(t, st) for t, st in runs if t != ""]
        lines, cur, curw = [], [], 0.0
        def style_of(st, t):
            b = bold or (st in ("b", "math") and False)
            i = italic or (st == "i")
            sub = st == "sub"
            sup = st == "sup"
            return b, i, sub, sup
        for text, st in runs:
            b, i, sub, sup = style_of(st, text)
            fs = size * (0.72 if (sub or sup) else 1.0)
            # 以空格切词，过长再按字符切
            toks = re.split(r"(?<= )", text)
            for tok in toks:
                if not tok:
                    continue
                w = self._w(tok, fs, b, i)
                if curw + w <= width or not cur:
                    cur.append((tok, st, w)); curw += w
                    continue
                # 需要换行
                lines.append(cur); cur, curw = [], 0.0
                if w <= width:
                    cur.append((tok, st, w)); curw = w
                else:
                    piece = ""
                    for ch in tok:
                        cw = self._w(piece + ch, fs, b, i)
                        if curw + cw > width and (piece or cur):
                            if piece:
                                cur.append((piece, st, self._w(piece, fs, b, i)))
                            lines.append(cur); cur, curw = [], 0.0
                            piece = ch
                            curw = self._w(ch, fs, b, i)
                        else:
                            piece += ch
                    if piece:
                        cur.append((piece, st, self._w(piece, fs, b, i)))
                        curw += self._w(piece, fs, b, i)
        if cur:
            lines.append(cur)
        return lines
    def draw_runs_line(self, line, x, baseline, size, bold=False, italic=False, align="left", width=0.0):
        total = sum(w for _, _, w in line)
        if align == "center":
            x = x + (width - total) / 2
        elif align == "right":
            x = x + (width - total)
        for text, st, w in line:
            b = bold or (st == "b")
            i = italic or (st == "i")
            fs, dy = size, 0.0
            if st == "sub":
                fs, dy = size * 0.72, size * 0.22
            elif st == "sup":
                fs, dy = size * 0.72, -size * 0.38
            self._face(b, i, FAM, fs)
            self.ctx.move_to(x, baseline + dy)
            self.ctx.set_source_rgb(0, 0, 0)
            self.ctx.show_text(text)
            x += w
        return total
    # ---- 块级 ----
    def para(self, text, size=10.5, bold=False, align="left", after=4.0, before=0.0,
             indent=0.0, width=None, lh=1.62, runs=None):
        width = (width if width else TW) - indent
        if runs is None:
            runs = inline_runs(text)
        lines = self.wrap(runs, width, size, bold)
        lh_pt = size * lh
        need = len(lines) * lh_pt + before + after
        self.need(need)
        y = self.y + before
        for ln in lines:
            self.draw_runs_line(ln, ML + indent, y + size * 1.12, size, bold, align=align, width=width)
            y += lh_pt
        self.y = y + after
    def need(self, h):
        if self.y + h > H - MB:
            self.new_page()
    def h1(self, text):
        self.para("**%s**" % text, size=15.5, bold=True, before=16, after=3, lh=1.4)
        self.need(2)
        self.ctx.set_line_width(0.9)
        self.ctx.move_to(ML, self.y); self.ctx.line_to(W - MR, self.y)
        self.ctx.set_source_rgb(0.25, 0.25, 0.25); self.ctx.stroke()
        self.y += 8
    def h2(self, text):
        self.para("**%s**" % text, size=12.2, bold=True, before=10, after=2, lh=1.45)
    def eq(self, tex):
        self.para("", size=10.5, align="center", before=3, after=7, runs=math_runs(tex))
    def img(self, path, cap):
        try:
            s = cairo.ImageSurface.create_from_png(path)
        except Exception:
            self.para("[图片缺失] %s" % path, size=9); return
        iw, ih = s.get_width(), s.get_height()
        maxw, maxh = TW * 0.95, 250.0
        sc = min(maxw / iw, maxh / ih)
        dw, dh = iw * sc, ih * sc
        capruns = inline_runs(cap)
        capw = TW
        caplines = self.wrap(capruns, capw, 8.6)
        caph = len(caplines) * 8.6 * 1.5
        self.need(dh + caph + 18)
        self.ctx.save()
        self.ctx.translate(ML + (TW - dw) / 2, self.y)
        self.ctx.scale(sc, sc)
        self.ctx.set_source_surface(s, 0, 0)
        self.ctx.paint()
        self.ctx.restore()
        self.y += dh + 5
        for ln in caplines:
            self.draw_runs_line(ln, ML, self.y + 8.6 * 1.1, 8.6, align="center", width=TW)
            self.y += 8.6 * 1.5
        self.y += 10
    def table(self, rows):
        def cells(r):
            return [c.strip() for c in r.strip().strip("|").split("|")]
        hdr = cells(rows[0]); sep = cells(rows[1]) if len(rows) > 1 else []
        body = [cells(r) for r in rows[2:]]
        ncol = len(hdr)
        weights = [max(3, sep[k].count("-")) if k < len(sep) else 10 for k in range(ncol)]
        tot = sum(weights)
        widths = [TW * w / tot for w in weights]
        FS, PAD = 8.4, 4.5
        def prep(row, bold):
            out, maxh = [], 0.0
            for k in range(ncol):
                c = row[k] if k < len(row) else ""
                lines = self.wrap(inline_runs(c), widths[k] - 2 * PAD, FS, bold)
                lh = FS * 1.38
                maxh = max(maxh, len(lines) * lh)
                out.append((lines, lh))
            return out, maxh + 2 * PAD
        def draw(row, y, h, bold=False, shade=False):
            x = ML
            if shade:
                self.ctx.set_source_rgb(0.92, 0.92, 0.92)
                self.ctx.rectangle(ML, y, TW, h); self.ctx.fill()
            for k in range(ncol):
                self.ctx.set_source_rgb(0.4, 0.4, 0.4); self.ctx.set_line_width(0.5)
                self.ctx.rectangle(x, y, widths[k], h); self.ctx.stroke()
                x += widths[k]
            x = ML
            prepped, _ = prep(row, bold)
            for k in range(ncol):
                lines, lh = prepped[k]
                yy = y + PAD
                num = k > 0
                for ln in lines:
                    self.draw_runs_line(ln, x + PAD, yy + FS * 1.05, FS, bold,
                                        align=("center" if num else "left"), width=widths[k] - 2 * PAD)
                    yy += lh
                x += widths[k]
        ph, hh = prep(hdr, True)
        self.need(hh * 2 + 24)
        draw(hdr, self.y, hh, bold=True, shade=True)
        self.y += hh
        for r in body:
            _, rh = prep(r, False)
            if self.y + rh > H - MB:
                self.new_page()
                draw(hdr, self.y, hh, bold=True, shade=True)
                self.y += hh
            draw(r, self.y, rh)
            self.y += rh
        self.y += 11

def parse(path):
    lines = open(path, encoding="utf-8").read().split("\n")
    meta = {}
    if lines and lines[0].strip() == "---":
        j = 1
        while j < len(lines) and lines[j].strip() != "---":
            j += 1
        for l in lines[1:j]:
            if ":" in l:
                k, v = l.split(":", 1)
                meta[k.strip()] = v.strip().strip('"')
        lines = lines[j + 1:]
    blocks, buf = [], []
    def flush():
        nonlocal buf
        if buf:
            t = " ".join(x.strip() for x in buf).strip()
            if t: blocks.append(("p", t))
            buf = []
    i = 0
    while i < len(lines):
        s = lines[i].strip()
        if not s:
            flush(); i += 1; continue
        if s.startswith("$$"):
            flush()
            body = s[2:]
            if body.endswith("$$"):
                body = body[:-2]
            else:
                i += 1
                while i < len(lines) and "$$" not in lines[i]:
                    body += " " + lines[i].strip(); i += 1
                if i < len(lines):
                    body += " " + lines[i].replace("$$", "").strip()
            blocks.append(("eq", body.strip())); i += 1; continue
        if s.startswith("!["):
            flush()
            m = re.match(r"!\[(.*?)\]\((.*?)\)", s)
            if m: blocks.append(("img", (m.group(1), m.group(2))))
            i += 1; continue
        if s.startswith("|"):
            flush()
            rows = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                rows.append(lines[i].strip()); i += 1
            blocks.append(("table", rows)); continue
        if s.startswith("@@center"):
            flush()
            blocks.append(("center", s[len("@@center"):].strip())); i += 1; continue
        if s.startswith("#"):
            flush()
            lvl = len(s) - len(s.lstrip("#"))
            blocks.append(("h%d" % min(lvl, 3), s.lstrip("#").strip())); i += 1; continue
        if re.match(r"^(-|\d+\.)\s+", s):
            flush()
            blocks.append(("li", re.sub(r"^(-|\d+\.)\s+", "", s))); i += 1; continue
        buf.append(s); i += 1
    flush()
    return meta, blocks

def main(md, out):
    meta, blocks = parse(md)
    d = PDF(out)
    if meta.get("cover", "yes") != "no":
        d.y = 210
        d.para("**%s**" % meta.get("title", ""), size=19, bold=True, align="center", after=16, lh=1.5)
        d.para(meta.get("subtitle", ""), size=12.5, align="center", after=70)
        d.para(meta.get("author", ""), size=11, align="center", after=8)
        d.para(meta.get("date", ""), size=11, align="center")
        d.new_page()
    for kind, pl in blocks:
        if kind == "p": d.para(pl)
        elif kind == "h1": d.h1(pl)
        elif kind == "h2": d.h2(pl)
        elif kind == "h3": d.para("**%s**" % pl, size=11, bold=True, before=6, after=2)
        elif kind == "eq": d.eq(pl)
        elif kind == "li": d.para("•　" + pl, indent=14)
        elif kind == "img": d.img(pl[1], pl[0])
        elif kind == "table": d.table(pl)
        elif kind == "center":
            d.para(pl, size=(17 if "研究生学业报告" in pl else 11), align="center",
                   after=(10 if "研究生学业报告" in pl else 3),
                   before=(0 if "研究生学业报告" in pl else 0), lh=1.5)
    d.surf.finish()
    print(f"OK {out}  页数 {d.page}")

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
