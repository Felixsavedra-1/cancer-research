#!/usr/bin/env bash
# Encode the record_demo.cjs screencast frames into docs/demo.gif. Needs ffmpeg + gifski.
# Usage: scripts/make_demo_gif.sh [FRAMES_DIR] [OUTPUT_GIF]   (defaults: /tmp/demo_rec -> docs/demo.gif)
# Env: FPS (default 12), QUALITY (gifski, default 80).
set -euo pipefail

REPO="$(cd "$(dirname "$0")/.." && pwd)"
IN="${1:-/tmp/demo_rec}"
OUT="${2:-$REPO/docs/demo.gif}"
FPS="${FPS:-12}"
GW=1120
GH=630

if [ ! -f "$IN/frames.json" ]; then
  echo "No frames.json in $IN. Record first (scripts/record_demo.cjs) or pass the folder." >&2
  exit 1
fi

TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

# Resample change-only frames to a fixed FPS.
python3 - "$IN" "$TMP" "$FPS" <<'PY'
import json, os, sys
src, dst, fps = sys.argv[1], sys.argv[2], float(sys.argv[3])
meta = json.load(open(os.path.join(src, "frames.json")))
frames = sorted(meta["frames"], key=lambda f: f["t"])
n = int((meta["end"] - meta["start"]) * fps)
j = 0
for i in range(n):
    t = meta["start"] + i / fps
    while j + 1 < len(frames) and frames[j + 1]["t"] <= t:
        j += 1
    os.symlink(os.path.join(src, "frames", frames[j]["file"]), os.path.join(dst, f"in_{i:05d}.jpg"))
print(f"{n} output frames from {len(frames)} captured")
PY

ffmpeg -loglevel error -i "$TMP/in_%05d.jpg" -vf "scale=$GW:$GH:flags=lanczos" "$TMP/f_%05d.png"
gifski --fps "$FPS" --width "$GW" --height "$GH" --quality "${QUALITY:-80}" -o "$OUT" "$TMP"/f_*.png

echo "Done: $OUT"
du -h "$OUT"
