"""Narration for the explainer video: one Kokoro (Apache-2.0, local) wav per scene.

Writes video/narration.wav and video/narration.json (seconds per scene, pauses included);
build.py takes the scene lengths from the json, so voice, subtitles and pictures stay in step.
Model files: data/tts/ (kokoro-onnx release model-files-v1.0).
"""
import json
import re
import sys
from pathlib import Path

import numpy as np
import soundfile as sf

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import build as B  # noqa: E402
from kokoro_onnx import Kokoro  # noqa: E402

PAUSE = 0.9  # seconds after each scene
SAY = [(r"(\d[\d,.]*) / (\d[\d,.]*)", r"\1 against \2 expected"), ("σ", " sigma"), ("°", " degrees"), (r"(?<=\d) km\b", " kilometres"),
       (r"(?<=\d)[–-](?=\d)", " to "), ("×", " by "), ("−", "minus "), (r"\bZTF\b", "Z T F"), (r"\bIRSA\b", "Irsa"),
       (r"\bTLE\b", "T L E"), (r"\bMPC\b", "M P C"), (r"\bGEO\b", "geo"), (r"\bXE422\b", "X E four twenty-two"), (r"(?<=\d),(?=\d{3})", ""),
       (r"\bR of\b", "R of"), (r"\s—\s", ", "), ("%", " percent")]


def spoken(text):
    for a, b in SAY:
        text = re.sub(a, b, text)
    return text


def main():
    tts = Kokoro(str(B.ROOT / "data/tts/kokoro-v1.0.onnx"), str(B.ROOT / "data/tts/voices-v1.0.bin"))
    audio, secs, rate = [], {}, 24000
    for sc in B.parse_script():
        parts = []
        for sent in re.split(r"(?<=[.!?])\s+", spoken(sc["text"])):
            wav, rate = tts.create(sent, voice="af_heart", speed=1.08, lang="en-us")
            parts += [wav, np.zeros(int(0.22 * rate), dtype=wav.dtype)]
        wav = np.concatenate(parts + [np.zeros(int(PAUSE * rate), dtype=parts[0].dtype)])
        # whole video frames, so the picture does not drift from the voice
        n = int(np.ceil(len(wav) / rate * B.FPS)) * rate // B.FPS
        audio.append(np.pad(wav, (0, n - len(wav))))
        secs[sc["id"]] = n / rate
        print(sc["id"], f"{secs[sc['id']]:.1f} s", flush=True)
    sf.write(B.VIDEO / "narration.wav", np.concatenate(audio), rate)
    (B.VIDEO / "narration.json").write_text(json.dumps(secs, indent=1))
    print(f"total {sum(secs.values()) / 60:.1f} min")


if __name__ == "__main__":
    main()
