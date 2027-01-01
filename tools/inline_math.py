"""Render short TeX expressions as GitHub-safe text. Unsupported input returns None."""
from __future__ import annotations

import re


_SYMBOL = dict(zip(
    "alpha beta gamma delta epsilon varepsilon eta theta kappa lambda mu nu xi pi "
    "rho sigma tau phi varphi chi psi omega Delta Gamma Omega".split(),
    "αβγδϵεηθκλμνξπρστϕφχψωΔΓΩ"
))
_SYMBOL.update({
    "gt": ">", "lt": "<", "ge": "≥", "le": "≤", "geq": "≥", "leq": "≤",
    "ne": "≠", "in": "∈", "times": "×", "cdot": "·", "pm": "±", "mp": "∓",
    "otimes": "⊗", "oplus": "⊕", "approx": "≈", "simeq": "≃", "perp": "⊥",
    "mapsto": "↦", "hookrightarrow": "↪", "to": "→", "downarrow": "↓",
    "cap": "∩", "infty": "∞", "ell": "ℓ", "top": "⊤", "nabla": "∇",
    "lVert": "‖", "rVert": "‖", "|": "‖", "langle": "⟨", "rangle": "⟩",
    "{": "{", "}": "}", ",": " ", " ": " ", "partial": "∂", "cdots": "⋯",
})
_FONTS = {"mathbb": {"R": "ℝ", "Q": "ℚ", "N": "ℕ", "Z": "ℤ"},
          "mathcal": {"L": "ℒ", "B": "ℬ", "E": "ℰ", "D": "𝒟"}}
_FUNCS = set("sin cos arcsin log exp min max det sup inf".split())
_ENTITY = str.maketrans({c: f"&#{ord(c)};" for c in "&<>|*[]!_{}#~`"})
_OP = "=<>≤≥≠∈×·⊗⊕≈≃⊥↦↪→↓∩"
_PLAIN = re.compile(r"[A-Za-z0-9()[\].,:=+*/!|'<> -]")
_TOKEN = re.compile(r"\\(?:[A-Za-z]+|.)|.")


def inline(tex: str) -> str | None:
    """Return escaped prose math, or request the full renderer for complex TeX."""
    if not tex or len(tex) > 100 or "\n" in tex or tex.endswith("\\") or "<" in tex or ">" in tex:
        return None
    tokens = _TOKEN.findall(tex)[::-1]

    def atom(depth: int) -> str:
        t = tokens.pop()
        while t == " ":
            t = tokens.pop()
        if t == "{":
            return group(depth, True)
        if t.startswith("\\"):
            cmd = t[1:]
            if cmd in _SYMBOL:
                return _SYMBOL[cmd]
            if cmd in _FUNCS:
                return cmd
            if cmd in _FONTS:
                return _FONTS[cmd][atom(depth)]
            if cmd in ("mathrm", "operatorname"):
                name = atom(depth)
                if name.isalpha():
                    return name
            if cmd == "sqrt":
                root = atom(depth)
                if root.isalnum():
                    return "√" + (root if len(root) == 1 or root.isdigit() else f"({root})")
            raise ValueError
        if not _PLAIN.fullmatch(t):
            raise ValueError
        return {"-": "−", "'": "′"}.get(t, t)

    def group(depth: int, braced: bool = False) -> str:
        out = []
        prev = ""
        opening = True
        bars = {"|": False, "‖": False}
        while tokens and tokens[-1] != "}":
            if tokens[-1] == " ":
                tokens.pop()
                continue
            if tokens[-1] in ("^", "_"):
                if opening or depth:
                    raise ValueError
                tag = "sup" if tokens.pop() == "^" else "sub"
                val = atom(depth + 1)
                out.append(f"<{tag}>{val}</{tag}>")
                continue
            val = atom(depth)
            binary = val in _OP or (val in "+−±∓" and not opening)
            if val in bars:
                bars[val] = not bars[val]
                opening = bars[val]
            else:
                opening = binary or val in "([{⟨,/"
            if binary and prev and prev not in "([⟨" and not depth:
                out.append(" ")
            elif prev.startswith("√") and val.isalnum():
                out.append(" ")
            elif (val in _FUNCS and prev and prev not in "([⟨" or
                  prev in _FUNCS and val not in "([" and not binary):
                out.append(" ")
            out.append(val)
            if (binary or val == ",") and not depth:
                out.append(" ")
            prev = val
        if braced:
            if tokens.pop() != "}":
                raise ValueError
        if not out:
            raise ValueError
        return "".join(out).strip()

    try:
        value = group(0)
        if tokens or len(re.sub(r"</?su[bp]>", "", value)) > 54:
            return None
        # Only parser-generated tags can pass through unescaped.
        return "".join(t if i % 2 else t.translate(_ENTITY)
                       for i, t in enumerate(re.split(r"(</?su[bp]>)", value)))
    except (KeyError, ValueError, IndexError):
        return None
