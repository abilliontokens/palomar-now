"""Render the Palomar Now explainer: matplotlib scenes -> ffmpeg, 1080p30.

Usage (repo root):  .venv/Scripts/python.exe video/scenes/build.py [--workers N] [--check-only]
Every number on screen comes from video/values.json (see lib.V). Subtitles are
burned in from the narration in video/script.md and also written to
video/subtitles.srt. If video/narration.wav exists it is mixed in as the
narration track; otherwise a silent track is muxed.
"""
import argparse
import json
import math
import os
import re
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
VIDEO = HERE.parent
ROOT = VIDEO.parent
sys.path.insert(0, str(HERE))

FPS = 30
WPHASE = 10          # distinct phases rendered per second (rest are repeats)
WORDS_PER_SEC = 2.35
MIN_SCENE, MAX_SCENE = 7.0, 60.0

REGISTRY = {
    "S01": ("scene_title", "s01_title"), "S02": ("scene_title", "s02_flashes"),
    "S15": ("scene_title", "s15_close"),
    "S03": ("scene_claim", "s03_dispute"), "S04": ("scene_claim", "s04_why_ztf"),
    "S05": ("scene_geo", "s05_cone"), "S06": ("scene_geo", "s06_sweep"),
    "S07": ("scene_geo", "s07_glint_train"),
    "S08": ("scene_data", "s08_data"), "S09": ("scene_data", "s09_cutflow"),
    "S10": ("scene_data", "s10_families"),
    "S11": ("scene_results", "s11_controls"), "S12": ("scene_results", "s12_poss1"),
    "S13": ("scene_results", "s13_main"), "S16": ("scene_results", "s16_lines"), "S17": ("scene_results", "s17_starlike"), "S14": ("scene_results", "s14_limitations"),
}

VALUES = json.loads((VIDEO / "values.json").read_text(encoding="utf-8"))["values"]


def resolve(text):
    def rep(m):
        pending_form, key = bool(m.group(1)), m.group(2)
        e = VALUES.get(key)
        if e is None:
            raise KeyError(f"script token {{{{{key}}}}} not in values.json")
        if e["value"] is None:
            return "numbers pending"
        return str(e["value"])
    return re.sub(r"\{\{(pending:)?([A-Za-z0-9_]+)\}\}", rep, text)


def parse_script():
    txt = (VIDEO / "script.md").read_text(encoding="utf-8")
    scenes = []
    for m in re.finditer(r"^##\s+(S\d+)\s+—.*$", txt, re.M):
        start = txt.index("\n", m.start()) + 1
        nxt = txt.find("\n## ", start)
        body = txt[start:nxt if nxt >= 0 else len(txt)]
        nm = re.search(r"Narration:\s*(.*?)(?=\n## |\Z)", body, re.S)
        if not nm:
            raise ValueError(f"{m.group(1)}: no Narration: paragraph")
        narration = " ".join(nm.group(1).split())
        scenes.append({"id": m.group(1), "raw": narration, "text": resolve(narration)})
    return scenes


def scene_duration(text):
    words = len(text.split())
    return min(MAX_SCENE, max(MIN_SCENE, words / WORDS_PER_SEC))


def cues_for(scene, dur, t0):
    """Cues covering [t0, t0+dur): sentences split into <=140-char chunks,
    proportional to length, so no cue needs more than 2 subtitle lines."""
    sents = [s.strip() for s in re.split(r"(?<=[.!?])\s+", scene["text"]) if s.strip()]
    chunks = []
    for s in sents:
        cur = ""
        for w in s.split():
            if len(cur) + 1 + len(w) > 140 and cur:
                chunks.append(cur); cur = w
            else:
                cur = (cur + " " + w).strip()
        if cur:
            chunks.append(cur)
    total = sum(len(s) for s in chunks) or 1
    cues, t = [], t0
    for s in chunks:
        d = dur * len(s) / total
        cues.append({"start": t, "end": t + d, "text": s})
        t += d
    return cues


def fmt_ts(sec):
    ms = int(round(sec * 1000))
    h, ms = divmod(ms, 3600000); m, ms = divmod(ms, 60000); s, ms = divmod(ms, 1000)
    return f"{h:02d}:{m:02d}:{s:02d},{ms:03d}"


def write_srt(scenes, path):
    out, t0, idx = [], 0.0, 1
    for sc in scenes:
        for c in cues_for(sc, sc["dur"], t0):
            out.append(f"{idx}\n{fmt_ts(c['start'])} --> {fmt_ts(c['end'])}\n{c['text']}\n")
            idx += 1
        t0 += sc["dur"]
    path.write_text("\n".join(out), encoding="utf-8")


def _strip_png(text):
    """Pillow subtitle strip (RGBA PNG bytes), bottom band matching full_ax."""
    import io
    from PIL import Image, ImageDraw, ImageFont

    font = None
    for cand in (r"C:\Windows\Fonts\arial.ttf", r"C:\Windows\Fonts\DejaVuSans.ttf",
                 "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"):
        if os.path.exists(cand):
            font = ImageFont.truetype(cand, 34)
            break
    W, SH = 1920, 156  # 0.145 * 1080 ~= 157 px reserved by lib.full_ax
    img = Image.new("RGBA", (W, SH), (0, 0, 0, 0))
    d = ImageDraw.Draw(img)
    words, lines, cur = text.split(), [], ""
    for w in words:
        trial = (cur + " " + w).strip()
        if d.textlength(trial, font=font) > 1760 and cur:
            lines.append(cur); cur = w
        else:
            cur = trial
    if cur:
        lines.append(cur)
    lines = lines[:3]
    lh = 44
    y = (SH - lh * len(lines)) // 2
    for ln in lines:
        tw = d.textlength(ln, font=font)
        x = (W - tw) / 2
        d.rectangle([x - 16, y - 5, x + tw + 16, y + lh - 7], fill=(0, 0, 0, 175))
        d.text((x, y), ln, font=font, fill=(255, 255, 255, 255))
        y += lh
    buf = io.BytesIO(); img.save(buf, format="PNG")
    return buf.getvalue()


def _render_one(task):
    """Worker: draw one keyframe, composite subtitle strip, return raw RGBA."""
    import importlib
    import io as _io

    mod_name, func_name, phase, strip_png = task
    sys.path.insert(0, str(HERE))
    import lib
    mod = importlib.import_module(mod_name)
    fig = lib.new_fig()
    getattr(mod, func_name)(fig, phase)
    raw = lib.frame_bytes(fig)
    import matplotlib.pyplot as plt
    plt.close(fig)
    if strip_png:
        from PIL import Image
        im = Image.frombytes("RGBA", (1920, 1080), raw)
        strip = Image.open(_io.BytesIO(strip_png)).convert("RGBA")
        im.alpha_composite(strip, (0, 1080 - strip.height))
        return im.tobytes()
    return raw


def find_ffmpeg():
    for cand in (r"C:\Users\james\AppData\Local\Microsoft\WinGet\Links\ffmpeg.exe", "ffmpeg"):
        try:
            subprocess.run([cand, "-version"], capture_output=True, check=True)
            return cand
        except Exception:
            continue
    raise RuntimeError("ffmpeg not found")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--check-only", action="store_true", help="parse script, print timeline, exit")
    args = ap.parse_args()

    scenes = parse_script()
    timing = VIDEO / "narration.json"  # written by narrate.py together with narration.wav
    spoken = json.loads(timing.read_text()) if timing.exists() else {}
    for sc in scenes:
        sc["dur"] = spoken.get(sc["id"]) or scene_duration(sc["text"])
    total = sum(s["dur"] for s in scenes)
    print(f"{len(scenes)} scenes, {total/60:.1f} min ({'narration timing' if spoken else f'{WORDS_PER_SEC} words/s'})")
    t0 = 0.0
    for sc in scenes:
        print(f"  {sc['id']}  {sc['dur']:5.1f}s  @{t0:6.1f}s  @{fmt_ts(t0)}")
        t0 += sc["dur"]
    write_srt(scenes, VIDEO / "subtitles.srt")
    print(f"wrote {VIDEO/'subtitles.srt'}")
    if args.check_only:
        return

    # global cue timeline (for burned subtitles)
    all_cues, t0 = [], 0.0
    for sc in scenes:
        all_cues += cues_for(sc, sc["dur"], t0)
        t0 += sc["dur"]

    def cue_at(t):
        for c in all_cues:
            if c["start"] <= t < c["end"]:
                return c["text"]
        return all_cues[-1]["text"] if all_cues else ""

    strips = {}
    def strip_for(text):
        if text not in strips:
            strips[text] = _strip_png(text)
        return strips[text]

    out = VIDEO / "render" / "palomar_now.mp4"
    out.parent.mkdir(exist_ok=True)
    ffmpeg = find_ffmpeg()
    narration = VIDEO / "narration.wav"
    cmd = [ffmpeg, "-y", "-f", "rawvideo", "-pix_fmt", "rgba", "-s", "1920x1080",
           "-r", str(FPS), "-i", "-"]
    if narration.exists():
        cmd += ["-i", str(narration), "-map", "0:v", "-map", "1:a"]
        print(f"narration hook: mixing {narration}")
    else:
        cmd += ["-f", "lavfi", "-i", "anullsrc=r=48000:cl=stereo", "-map", "0:v", "-map", "1:a"]
        print("narration hook: no narration.wav yet — silent AAC track muxed")
    cmd += ["-c:v", "libx264", "-preset", "veryfast", "-crf", "20", "-pix_fmt", "yuv420p",
            "-r", str(FPS), "-c:a", "aac", "-shortest", str(out)]
    print(" ".join(f'"{c}"' if " " in c else c for c in cmd))

    t_start = time.time()
    frame_no = 0
    with subprocess.Popen(cmd, stdin=subprocess.PIPE) as proc:
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            clock = 0.0
            for sc in scenes:
                mod_name, func_name = REGISTRY[sc["id"]]
                n_frames = int(round(sc["dur"] * FPS))
                n_keys = max(1, int(round(sc["dur"] * WPHASE)))
                key_of = [min(n_keys - 1, int(f * n_keys / n_frames)) for f in range(n_frames)]
                tasks = []
                for k in range(n_keys):
                    phase = (k + 0.5) / n_keys
                    t_mid = clock + phase * sc["dur"]
                    tasks.append((mod_name, func_name, phase, strip_for(cue_at(t_mid))))
                repeats = [key_of.count(k) for k in range(n_keys)]
                CH = 24
                for i in range(0, len(tasks), CH):
                    for j, raw in enumerate(ex.map(_render_one, tasks[i:i + CH])):
                        for _ in range(repeats[i + j]):
                            proc.stdin.write(raw)
                        del raw
                frame_no += n_frames
                clock += sc["dur"]
                print(f"  {sc['id']} done ({frame_no} frames, {time.time()-t_start:.0f}s)", flush=True)
        proc.stdin.close()
        proc.wait()
    if proc.returncode != 0:
        raise SystemExit(f"ffmpeg failed rc={proc.returncode}")
    print(f"wrote {out}  ({out.stat().st_size/1e6:.1f} MB, {time.time()-t_start:.0f}s)")


if __name__ == "__main__":
    main()
