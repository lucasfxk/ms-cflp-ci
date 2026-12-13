#!/usr/bin/env python3
"""
Visualizador de soluções do MS-CFLP-CI (Ceschia & Schaerf, 2024).

Cada linha da solução (matriz Φ) é:  f1  f2  q1  q2
  - f1, f2 : facilidades que atendem o cliente (-1 = não existe)
  - q1, q2 : quantidades fornecidas por f1 e f2
A linha i corresponde ao cliente i.

Controles no canvas:
  - Arrastar com botão esquerdo: mover
  - Roda do mouse: zoom (em torno do cursor)
  - Clique em um nó: destaca o nó e suas ligações (o resto fica esmaecido)
  - Clique no espaço vazio (ou no mesmo nó): remove o destaque

Layout "por afinidade" requer numpy (sudo apt install python3-numpy).
"""
import math
import re
import tkinter as tk
from tkinter import ttk, messagebox

EXEMPLO = """0\t2\t11\t6
1\t-1\t8\t0
2\t-1\t16\t0
0\t-1\t18\t0
1\t-1\t9\t0
0\t-1\t11\t0"""

PALETA = [
    "#4e79a7", "#f28e2b", "#e15759", "#76b7b2", "#59a14f", "#edc948",
    "#b07aa1", "#ff9da7", "#9c755f", "#bab0ac", "#1f77b4", "#d62728",
]

LAYOUT_GRADE = "Grade"
LAYOUT_AFINIDADE = "Por afinidade (forças)"
MAX_FAC_AFINIDADE = 1500
ALPHA_DIM = 0.18


def clarear(cor_hex, alpha=ALPHA_DIM):
    """Mistura a cor com branco (alpha = quanto da cor original resta)."""
    r, g, b = (int(cor_hex[i:i + 2], 16) for i in (1, 3, 5))
    r, g, b = (int(c * alpha + 255 * (1 - alpha)) for c in (r, g, b))
    return f"#{r:02x}{g:02x}{b:02x}"


def parse_solucao(texto, base):
    """Retorna lista de (f1, f2, q1, q2) com facilidades 0-indexadas (-1 = nenhuma)."""
    linhas = [l.strip() for l in texto.strip().splitlines() if l.strip()]
    if not linhas:
        raise ValueError("Nenhuma solução informada.")
    sol = []
    for k, l in enumerate(linhas, 1):
        partes = [p for p in re.split(r"[\s,;]+", l.strip("[]|")) if p]
        if len(partes) != 4:
            raise ValueError(f"Linha {k}: esperadas 4 colunas, encontradas {len(partes)}.")
        try:
            f1, f2 = int(partes[0]), int(partes[1])
            q1, q2 = float(partes[2]), float(partes[3])
        except ValueError:
            raise ValueError(f"Linha {k}: valores não numéricos.")
        if f1 != -1:
            f1 -= base
        if f2 != -1:
            f2 -= base
        if f1 == -1 and f2 == -1:
            raise ValueError(f"Linha {k}: cliente sem nenhum fornecedor.")
        if f1 == -1:  # normaliza: o primeiro fornecedor sempre existe
            f1, f2, q1, q2 = f2, -1, q2, 0
        if f1 < 0:
            raise ValueError(f"Linha {k}: índice de facilidade inválido (verifique a base 0/1).")
        if f2 < 0:
            f2, q2 = -1, 0
        sol.append((f1, f2, q1, q2))
    return sol


def fmt(q):
    return str(int(q)) if float(q).is_integer() else f"{q:.2f}"


class Modelo:
    """Calcula estatísticas e layout (coordenadas no 'mundo')."""

    def __init__(self, sol, layout=LAYOUT_GRADE):
        self.sol = sol
        self.n = len(sol)
        self.carga = {}
        self.clientes_de = {}      # facilidade -> clientes que a usam (qualquer posição)
        self.primarios = {}        # facilidade -> clientes cujo f1 é ela
        for c, (f1, f2, q1, q2) in enumerate(sol):
            for f, q in ((f1, q1), (f2, q2)):
                if f >= 0:
                    self.carga[f] = self.carga.get(f, 0) + q
                    self.clientes_de.setdefault(f, []).append(c)
            self.primarios.setdefault(f1, []).append(c)
        self.abertas = sorted(self.carga)
        self.dois_fornec = sum(1 for s in sol if s[1] >= 0)
        self.aviso = ""
        self._aneis()
        self.layout(layout)

    # ---- clientes em anéis ao redor da facilidade principal
    def _aneis(self):
        esp = 26.0
        self.raios, self.aneis = {}, {}
        for f in self.abertas:
            restantes = list(self.primarios.get(f, []))
            pos, r, i = [], 55.0, 0
            while restantes:
                r = 55.0 + i * esp + esp
                cap = max(1, int(2 * math.pi * r / esp))
                grupo, restantes = restantes[:cap], restantes[cap:]
                for j, c in enumerate(grupo):
                    ang = 2 * math.pi * j / len(grupo) + (i % 2) * 0.3
                    pos.append((c, r * math.cos(ang), r * math.sin(ang)))
                i += 1
            self.raios[f] = r + 30
            self.aneis[f] = pos

    # ---- posiciona as facilidades
    def layout(self, modo):
        self.aviso = ""
        fpos = None
        if modo == LAYOUT_AFINIDADE:
            fpos = self._layout_afinidade()
        if fpos is None:
            fpos = self._layout_grade()
        self.fpos = fpos
        self.cpos = {}
        for f in self.abertas:
            cx, cy = fpos[f]
            for c, dx, dy in self.aneis[f]:
                self.cpos[c] = (cx + dx, cy + dy)

    def _layout_grade(self):
        k = len(self.abertas)
        cols = max(1, math.ceil(math.sqrt(k)))
        cel = 2 * max(self.raios.values()) + 40 if self.raios else 200
        return {f: ((i % cols) * cel, (i // cols) * cel) for i, f in enumerate(self.abertas)}

    def _layout_afinidade(self):
        """Layout por forças: facilidades que compartilham clientes (f1/f2) ficam próximas,
        e os círculos (facilidade + seus clientes) não se sobrepõem."""
        try:
            import numpy as np
        except ImportError:
            self.aviso = " [numpy não instalado: usando grade. sudo apt install python3-numpy]"
            return None
        ks = self.abertas
        k = len(ks)
        if k < 2:
            return None
        if k > MAX_FAC_AFINIDADE:
            self.aviso = f" [mais de {MAX_FAC_AFINIDADE} facilidades abertas: usando grade]"
            return None
        idx = {f: i for i, f in enumerate(ks)}
        r = np.array([self.raios[f] for f in ks], dtype=float)
        W = np.zeros((k, k))
        for f1, f2, _, _ in self.sol:
            if f2 >= 0:
                W[idx[f1], idx[f2]] += 1
                W[idx[f2], idx[f1]] += 1
        sqW = np.sqrt(W)

        rng = np.random.default_rng(0)
        span = math.sqrt(float(np.sum((2 * r) ** 2)))
        pos = rng.uniform(-span / 2, span / 2, (k, 2))
        mind = r[:, None] + r[None, :] + 15.0
        np.fill_diagonal(mind, 0.0)

        def vetores():
            d = pos[:, None, :] - pos[None, :, :]
            dist = np.sqrt((d ** 2).sum(-1))
            np.fill_diagonal(dist, 1.0)
            dist = np.maximum(dist, 1e-6)
            return d / dist[..., None], dist

        iters = 400 if k <= 200 else 150
        for it in range(iters):
            passo = span * 0.05 * (1 - it / iters) + 1.0
            u, dist = vetores()
            mag = -0.3 * sqW * np.maximum(dist - mind, 0)      # atração (mola)
            over = np.maximum(mind - dist, 0)
            np.fill_diagonal(over, 0)
            mag += 0.5 * over                                    # anti-sobreposição
            mag += 0.02 * (mind ** 2) / dist                     # repulsão fraca
            força = (mag[..., None] * u).sum(1) - 0.01 * pos     # gravidade leve
            norma = np.linalg.norm(força, axis=1, keepdims=True) + 1e-9
            pos += força / norma * np.minimum(norma, passo)

        # fase final: apenas resolve sobreposições
        for _ in range(500):
            u, dist = vetores()
            over = np.maximum(mind - dist, 0)
            np.fill_diagonal(over, 0)
            if over.max() < 0.5:
                break
            pos += ((0.5 * over)[..., None] * u).sum(1) * 0.6

        pos -= pos.mean(axis=0)
        return {f: (float(pos[i, 0]), float(pos[i, 1])) for i, f in enumerate(ks)}

    def resumo(self):
        return (f"{self.n} clientes | {len(self.abertas)} facilidades abertas | "
                f"{self.dois_fornec} clientes com 2 fornecedores{self.aviso}")


class App(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title("Visualizador MS-CFLP-CI")
        self.geometry("1200x720")
        self.modelo = None
        self.sel = None            # None | ("F", f) | ("C", c)
        self.s, self.ox, self.oy = 1.0, 0.0, 0.0
        self._drag = None
        self._moved = False

        # ---- painel esquerdo
        esq = ttk.Frame(self, padding=8)
        esq.pack(side="left", fill="y")
        ttk.Label(esq, text="Cole a solução (f1  f2  q1  q2):").pack(anchor="w")
        self.txt = tk.Text(esq, width=34, height=20, font=("Courier", 10), undo=True)
        self.txt.pack(fill="y", expand=True, pady=4)
        self.txt.insert("1.0", EXEMPLO)

        self.base = tk.IntVar(value=0)
        fb = ttk.LabelFrame(esq, text="Índice das facilidades")
        fb.pack(fill="x", pady=4)
        ttk.Radiobutton(fb, text="Começa em 0", variable=self.base, value=0).pack(anchor="w")
        ttk.Radiobutton(fb, text="Começa em 1 (como no artigo)", variable=self.base, value=1).pack(anchor="w")

        fl = ttk.LabelFrame(esq, text="Layout")
        fl.pack(fill="x", pady=4)
        self.layout_var = tk.StringVar(value=LAYOUT_AFINIDADE)
        cb = ttk.Combobox(fl, textvariable=self.layout_var, state="readonly",
                          values=[LAYOUT_GRADE, LAYOUT_AFINIDADE])
        cb.pack(fill="x", padx=4, pady=4)
        cb.bind("<<ComboboxSelected>>", lambda e: self.trocar_layout())

        self.show_edge_lbl = tk.BooleanVar(value=True)
        ttk.Checkbutton(esq, text="Mostrar quantidades nas arestas",
                        variable=self.show_edge_lbl, command=self.redesenhar).pack(anchor="w")
        self.show_ids = tk.BooleanVar(value=True)
        ttk.Checkbutton(esq, text="Mostrar rótulos dos nós",
                        variable=self.show_ids, command=self.redesenhar).pack(anchor="w")

        ttk.Button(esq, text="Visualizar", command=self.visualizar).pack(fill="x", pady=(8, 2))
        ttk.Button(esq, text="Ajustar à tela", command=self.ajustar).pack(fill="x", pady=2)
        ttk.Button(esq, text="Limpar destaque", command=self.limpar_sel).pack(fill="x", pady=2)
        ttk.Button(esq, text="Exemplo", command=self.exemplo).pack(fill="x", pady=2)

        leg = ttk.LabelFrame(esq, text="Legenda")
        leg.pack(fill="x", pady=6)
        ttk.Label(leg, text="■ quadrado = facilidade aberta\n● círculo = cliente\n"
                            "— linha cheia = 1º fornecedor\n- - tracejada = 2º fornecedor\n"
                            "Cliente laranja = 2 fornecedores\n"
                            "Clique em um nó para destacá-lo",
                  justify="left").pack(anchor="w")

        # ---- canvas
        dir_ = ttk.Frame(self)
        dir_.pack(side="left", fill="both", expand=True)
        self.cv = tk.Canvas(dir_, bg="white", highlightthickness=0)
        self.cv.pack(fill="both", expand=True)
        self.status = ttk.Label(dir_, text="Pronto.", anchor="w", padding=4)
        self.status.pack(fill="x")

        self.cv.bind("<ButtonPress-1>", self._press)
        self.cv.bind("<B1-Motion>", self._motion)
        self.cv.bind("<ButtonRelease-1>", self._release)
        self.cv.bind("<MouseWheel>", self._wheel)          # Windows / macOS
        self.cv.bind("<Button-4>", lambda e: self._zoom(e.x, e.y, 1.15))  # Linux
        self.cv.bind("<Button-5>", lambda e: self._zoom(e.x, e.y, 1 / 1.15))

        self.after(100, self.visualizar)

    # ------------------------------------------------------------ ações
    def exemplo(self):
        self.txt.delete("1.0", "end")
        self.txt.insert("1.0", EXEMPLO)
        self.base.set(0)
        self.visualizar()

    def visualizar(self):
        try:
            sol = parse_solucao(self.txt.get("1.0", "end"), self.base.get())
            self.modelo = Modelo(sol, self.layout_var.get())
        except Exception as e:
            messagebox.showerror("Erro na solução", str(e))
            return
        self.sel = None
        self.status.config(text=self.modelo.resumo())
        self.update_idletasks()
        self.ajustar()

    def trocar_layout(self):
        if not self.modelo:
            return
        self.modelo.layout(self.layout_var.get())
        self.status.config(text=self.modelo.resumo())
        self.ajustar()

    def limpar_sel(self):
        self.sel = None
        if self.modelo:
            self.status.config(text=self.modelo.resumo())
        self.redesenhar()

    def ajustar(self):
        if not self.modelo:
            return
        m = self.modelo
        xs = [p[0] for p in m.fpos.values()] + [p[0] for p in m.cpos.values()]
        ys = [p[1] for p in m.fpos.values()] + [p[1] for p in m.cpos.values()]
        x0, x1, y0, y1 = min(xs) - 60, max(xs) + 60, min(ys) - 60, max(ys) + 60
        w, h = max(self.cv.winfo_width(), 100), max(self.cv.winfo_height(), 100)
        self.s = min(w / (x1 - x0), h / (y1 - y0))
        self.ox = w / 2 - self.s * (x0 + x1) / 2
        self.oy = h / 2 - self.s * (y0 + y1) / 2
        self.redesenhar()

    # ------------------------------------------------------------ desenho
    def _w2s(self, x, y):
        return x * self.s + self.ox, y * self.s + self.oy

    def cor(self, f):
        return PALETA[f % len(PALETA)]

    def _raio_fac(self, f):
        return max(6, (14 + 3 * math.sqrt(len(self.modelo.clientes_de[f]))) * self.s)

    # destaque: funções que dizem se um item está em evidência
    def _fac_ativa(self, f):
        if self.sel is None:
            return True
        tipo, v = self.sel
        if tipo == "F":
            return f == v
        s = self.modelo.sol[v]
        return f in (s[0], s[1])

    def _cli_ativo(self, c):
        if self.sel is None:
            return True
        tipo, v = self.sel
        if tipo == "C":
            return c == v
        s = self.modelo.sol[c]
        return v in (s[0], s[1])

    def _aresta_ativa(self, c, f):
        if self.sel is None:
            return True
        tipo, v = self.sel
        return (tipo == "C" and c == v) or (tipo == "F" and f == v)

    def redesenhar(self):
        cv = self.cv
        cv.delete("all")
        m = self.modelo
        if not m:
            return
        # ordem: esmaecidos primeiro, destacados por cima
        for ativo in ((False, True) if self.sel is not None else (True,)):
            self._desenha_arestas(ativo)
            self._desenha_facilidades(ativo)
            self._desenha_clientes(ativo)

    def _desenha_arestas(self, ativo):
        m, cv, s = self.modelo, self.cv, self.s
        lw = max(1, min(4, s * 1.5)) * (1.6 if (ativo and self.sel) else 1)
        mostra_q = self.show_edge_lbl.get() and s > 0.9 and ativo
        for c, (f1, f2, q1, q2) in enumerate(m.sol):
            cx, cy = self._w2s(*m.cpos[c])
            for pos, (f, q) in enumerate(((f1, q1), (f2, q2))):
                if f < 0 or self._aresta_ativa(c, f) != ativo:
                    continue
                fx, fy = self._w2s(*m.fpos[f])
                cor = self.cor(f) if ativo else clarear(self.cor(f))
                kw = dict(fill=cor, width=lw if ativo else 1)
                if pos == 1:
                    kw["dash"] = (6, 4)
                cv.create_line(cx, cy, fx, fy, **kw)
                if mostra_q:
                    t = 0.5 if pos == 0 else 0.35
                    cv.create_text(cx + (fx - cx) * t, cy + (fy - cy) * t, text=fmt(q),
                                   fill="#333",
                                   font=("Helvetica", int(max(7, min(12, 8 * s)))))

    def _desenha_facilidades(self, ativo):
        m, cv, s = self.modelo, self.cv, self.s
        mostra_id = self.show_ids.get()
        for f in m.abertas:
            if self._fac_ativa(f) != ativo:
                continue
            x, y = self._w2s(*m.fpos[f])
            r = self._raio_fac(f)
            cor = self.cor(f) if ativo else clarear(self.cor(f))
            cv.create_rectangle(x - r, y - r, x + r, y + r, fill=cor,
                                outline="black" if ativo else clarear("#000000", 0.25),
                                width=2 if ativo else 1)
            if mostra_id:
                cv.create_text(x, y, text=f"F{f + self.base.get()}",
                               font=("Helvetica", int(max(8, min(16, 11 * s))), "bold"),
                               fill="white" if ativo else "#ffffff")
                if s > 0.6:
                    cv.create_text(x, y + r + 10 * min(s, 1.5),
                                   text=f"carga {fmt(m.carga[f])}",
                                   fill="#222" if ativo else "#bbbbbb",
                                   font=("Helvetica", int(max(7, min(12, 9 * s)))))

    def _desenha_clientes(self, ativo):
        m, cv, s = self.modelo, self.cv, self.s
        mostra_id = self.show_ids.get()
        rc = max(3, 9 * s)
        for c, (f1, f2, q1, q2) in enumerate(m.sol):
            if self._cli_ativo(c) != ativo:
                continue
            x, y = self._w2s(*m.cpos[c])
            fill = "#ff9800" if f2 >= 0 else self.cor(f1)
            if not ativo:
                fill = clarear(fill)
            cv.create_oval(x - rc, y - rc, x + rc, y + rc, fill=fill,
                           outline="black" if ativo else clarear("#000000", 0.25),
                           width=1.5 if (f2 >= 0 and ativo) else 1)
            if mostra_id and rc > 7:
                cv.create_text(x, y, text=f"{c + 1}",
                               fill="black" if ativo else "#bbbbbb",
                               font=("Helvetica", int(max(6, min(12, 7 * s)))))

    # ------------------------------------------------------------ interação
    def _press(self, e):
        self._drag = (e.x, e.y)
        self._moved = False

    def _motion(self, e):
        if not self._drag:
            return
        dx, dy = e.x - self._drag[0], e.y - self._drag[1]
        if abs(dx) + abs(dy) > 2:
            self._moved = True
        self.cv.move("all", dx, dy)
        self.ox += dx
        self.oy += dy
        self._drag = (e.x, e.y)

    def _release(self, e):
        if not self._moved:
            self._clique(e.x, e.y)
        self._drag = None

    def _wheel(self, e):
        self._zoom(e.x, e.y, 1.15 if e.delta > 0 else 1 / 1.15)

    def _zoom(self, x, y, fator):
        if not self.modelo:
            return
        novo = max(0.02, min(50.0, self.s * fator))
        fator = novo / self.s
        self.ox = x - (x - self.ox) * fator
        self.oy = y - (y - self.oy) * fator
        self.s = novo
        self.redesenhar()

    def _clique(self, x, y):
        m = self.modelo
        if not m:
            return
        b = self.base.get()
        novo, msg = None, m.resumo()
        achou = False
        for f in m.abertas:
            fx, fy = self._w2s(*m.fpos[f])
            r = self._raio_fac(f)
            if abs(x - fx) <= r and abs(y - fy) <= r:
                cs = ", ".join(str(c + 1) for c in m.clientes_de[f])
                novo = ("F", f)
                msg = (f"Facilidade {f + b}: carga total {fmt(m.carga[f])} | clientes: {cs}")
                achou = True
                break
        if not achou:
            rc = max(3, 9 * self.s)
            for c, (f1, f2, q1, q2) in enumerate(m.sol):
                cx, cy = self._w2s(*m.cpos[c])
                if (x - cx) ** 2 + (y - cy) ** 2 <= (rc + 2) ** 2:
                    msg = f"Cliente {c + 1}: F{f1 + b} ← {fmt(q1)}"
                    if f2 >= 0:
                        msg += f"  |  F{f2 + b} ← {fmt(q2)}"
                    msg += f"  (demanda {fmt(q1 + q2)})"
                    novo = ("C", c)
                    break
        if novo is not None and novo == self.sel:   # clicar de novo limpa
            novo, msg = None, m.resumo()
        self.sel = novo
        self.status.config(text=msg)
        self.redesenhar()


if __name__ == "__main__":
    App().mainloop()
