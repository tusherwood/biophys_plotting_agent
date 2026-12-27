"""
Local slide viewer for the plugin's decks: scroll through the slides, write a note per slide, send
the notes to Claude. Needs only python-pptx (the env that runs the plotting drivers has it); works
the same on macOS and Windows.

  python review_deck.py serve <analysis dir | deck.pptx> [--driver plot_experiment.py]
      serve the viewer on 127.0.0.1 and open it in the browser; runs until stopped, or until its
      last tab has been closed for --close-after minutes (default 10)
  python review_deck.py wait <same path>
      block until the user clicks "Send to Claude", print the notes, exit. Run it in the background:
      its exit is what wakes the Claude session. Exits with code 3 if the viewer is closed.
  python review_deck.py show <same path>
      print every note that was sent and not answered yet (e.g. in a new session)
  python review_deck.py reply <same path> <note id>... --status done|question [--text "..."]
      answer one or more notes; the viewer shows it beside each slide

Notes live in <dir name>_review.json beside the decks. A note is keyed by its deck and figure file
name (python-pptx stores the PNG's name in the picture's alt text), never by slide number, so it
stays with its figure when slides are added, dropped or reordered. The same file remembers the deck
and slide that were open, so a reopened viewer resumes there. The decks are only ever read.
"""
import argparse
import contextlib
import hashlib
import io
import json
import os
import re
import secrets
import signal
import sys
import tempfile
import threading
import time
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlsplit

HERE = Path(__file__).resolve().parent
DECK_ORDER = ("_figures", "_aux", "_breakouts", "_props_vs_time", "_dry", "_qc")
ACTIONS = ("change", "delete")       # a slide without a note is kept as it is
OPEN = ("sent", "working")          # sent = not picked up yet, working = printed for Claude
CLOSE_AFTER_MIN = 10
ABANDONED_S = 12 * 3600         # no word from any tab for this long: the browser crashed
PLACE_EVERY_S = 30              # how often a changed place is written to the (synced) notes file
ALIVE_S = 6                         # a heartbeat older than this means the process is gone
# This viewer's own ports: one per analysis dir open at the same time. Kept clear of the other local
# apps used beside it: 8765 AnkiConnect, 8766 obsidian-to-anki review, 8780 agentic-literature-explorer
# (8790 its parse_eval review, 5173 its frontend dev server).
PORTS = range(8770, 8780)
P14 = "{http://schemas.microsoft.com/office/powerpoint/2010/main}"
IMAGE_TYPES = {"image/png", "image/jpeg", "image/gif", "image/bmp", "image/webp"}


# ---------------------------------------------------------------------------
# Where things are
# ---------------------------------------------------------------------------
class Review:
    """The decks under review and the files that belong to them."""

    def __init__(self, target):
        target = Path(target).expanduser().resolve()
        if not target.exists():
            sys.exit(f"not found: {target}")
        self.only = target if target.is_file() else None
        if self.only and target.suffix.lower() != ".pptx":
            sys.exit(f"not a .pptx deck: {target}")
        self.dir = target.parent if self.only else target
        self.file = self.dir / f"{self.dir.name}_review.json"
        # heartbeats, the lock and the viewer's address are per machine: not in the (synced) data dir
        tag = hashlib.sha1(str(self.dir).encode("utf-8")).hexdigest()[:16]
        self.tmp = Path(tempfile.gettempdir()) / f"biophys_review_{tag}"

    def side(self, name) -> Path:
        return self.tmp.with_name(f"{self.tmp.name}_{name}")

    def decks(self) -> list:
        if self.only:
            return [self.only]
        found = [p for p in self.dir.glob("*.pptx") if not p.name.startswith(("~$", "."))]

        def rank(p):
            return next((i for i, s in enumerate(DECK_ORDER) if p.stem.endswith(s)), len(DECK_ORDER))
        return sorted(found, key=lambda p: (rank(p), p.name))

    # --- heartbeats ---
    def beat(self, name) -> None:
        with contextlib.suppress(OSError):
            self.side(name).touch()

    def alive(self, name) -> bool:
        try:
            return time.time() - self.side(name).stat().st_mtime < ALIVE_S
        except OSError:
            return False

    # --- the notes file ---
    @contextlib.contextmanager
    def locked(self):
        """Cross-process lock: the server and the wait / reply commands all write the notes."""
        lock = self.side("lock")
        deadline = time.time() + 10
        while True:
            try:
                os.close(os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY))
                break
            except (FileExistsError, PermissionError):
                with contextlib.suppress(OSError):
                    if time.time() - lock.stat().st_mtime > 8:      # left by a killed process
                        lock.unlink()
                        continue
                if time.time() > deadline:
                    raise TimeoutError(f"could not lock {lock}") from None
                time.sleep(0.03)
        try:
            yield
        finally:
            with contextlib.suppress(OSError):
                lock.unlink()

    def read(self) -> dict:
        for attempt in range(20):
            try:
                return json.loads(self.file.read_text(encoding="utf-8"))
            except FileNotFoundError:
                return {"version": 1, "driver": None, "next_id": 1, "notes": []}
            except PermissionError:         # Windows: a sync client has the file open for a moment
                if attempt == 19:
                    raise
                time.sleep(0.05)

    def write(self, data) -> None:
        tmp = self.file.with_name(self.file.name + ".tmp")
        tmp.write_text(json.dumps(data, indent=1, ensure_ascii=False), encoding="utf-8")
        for attempt in range(40):
            try:
                os.replace(tmp, self.file)
                return
            except PermissionError:
                if attempt == 39:
                    raise
                time.sleep(0.05)

    @contextlib.contextmanager
    def edit(self):
        with self.locked():
            data = self.read()
            yield data
            self.write(data)


# ---------------------------------------------------------------------------
# Reading a deck
# ---------------------------------------------------------------------------
def _sections(prs) -> dict:
    """{slide_id: section name} from the p14:sectionLst the toolkit writes."""
    return {int(s.get("id")): sec.get("name")
            for sec in prs.part._element.iter(f"{P14}section") for s in sec.iter(f"{P14}sldId")}


def _font_pt(text_frame, default):
    for para in text_frame.paragraphs:
        for run in para.runs:
            if run.font.size:
                return run.font.size.pt
    return default


def _bold(text_frame) -> bool:
    return any(r.font.bold for p in text_frame.paragraphs for r in p.runs)


def read_deck(path) -> tuple:
    """(slides, images). A slide is its shapes as boxes in fractions of the slide: the plugin's
    slides are one full-slide picture, or a title + table + caption. `partial` marks slides with
    anything the viewer can't draw."""
    from pptx import Presentation

    raw = Path(path).read_bytes()       # whole file at once: never holds the deck open on Windows
    if not raw:
        raise ValueError("this file is empty here, most likely an online-only Dropbox file. Make "
                         "it available offline, then it will appear.")
    prs = Presentation(io.BytesIO(raw))
    W, H = prs.slide_width, prs.slide_height
    sections = _sections(prs)
    slides, images, seen = [], {}, {}
    for n, slide in enumerate(prs.slides, 1):
        shapes, partial, pics, title, digest = [], False, [], None, hashlib.sha1()
        for sh in slide.shapes:
            if None in (sh.left, sh.top, sh.width, sh.height):
                partial = partial or not sh.is_placeholder
                continue
            box = {"x": sh.left / W, "y": sh.top / H, "w": sh.width / W, "h": sh.height / H}
            image = None
            with contextlib.suppress(Exception):    # linked pictures have no embedded image
                image = sh.image if sh.shape_type == 13 else None
            if image is not None and image.content_type in IMAGE_TYPES:
                sha = image.sha1
                images[sha] = (image.content_type, image.blob)
                name = sh._element.nvPicPr.cNvPr.get("descr") or sh.name
                pics.append(name)
                shapes.append({**box, "kind": "image", "sha": sha, "alt": name})
            elif getattr(sh, "has_table", False) and sh.has_table:
                rows = [[c.text for c in r.cells] for r in sh.table.rows]
                cell = sh.table.cell(min(1, len(rows) - 1), 0)
                shapes.append({**box, "kind": "table", "rows": rows,
                               "cols": [c.width / sh.width for c in sh.table.columns],
                               "pt": _font_pt(cell.text_frame, 12)})
            elif sh.has_text_frame and sh.text_frame.text.strip():
                text = sh.text_frame.text
                title = title or text.strip().splitlines()[0]
                shapes.append({**box, "kind": "text", "text": text, "bold": _bold(sh.text_frame),
                               "pt": _font_pt(sh.text_frame, 18)})
            elif not (sh.has_text_frame and sh.is_placeholder):
                partial = True
        digest.update(json.dumps(shapes, sort_keys=True).encode("utf-8"))
        name = pics[0] if pics else title or f"slide {n}"
        seen[name] = seen.get(name, 0) + 1
        key = name if seen[name] == 1 else f"{name}#{seen[name]}"
        slides.append({"n": n, "key": key, "is_figure": bool(pics), "shapes": shapes,
                       "partial": partial, "section": sections.get(slide.slide_id),
                       "sha": digest.hexdigest()})
    return slides, images, W / 12700


class Decks:
    """Parsed decks, re-read when a file changes. A deck caught half-written (or briefly missing)
    keeps its previous slides until it can be read again."""

    def __init__(self, review):
        self.review, self.cache, self.lock = review, {}, threading.Lock()

    def load(self) -> list:
        with self.lock:
            out = []
            for path in self.review.decks():
                old = self.cache.get(path.name)
                try:
                    st = path.stat()
                    stamp = (st.st_mtime_ns, st.st_size)
                    if old and old["stamp"] == stamp:
                        out.append(old)
                        continue
                    slides, images, width_pt = read_deck(path)
                    new = {"stamp": stamp, "name": path.name, "slides": slides, "images": images,
                           "width_pt": width_pt, "error": None, "mtime": st.st_mtime}
                except Exception as e:      # any unreadable file must not take the viewer down
                    if old and old["slides"]:
                        out.append(old)
                        continue
                    new = {"stamp": None, "name": path.name, "slides": [], "images": {},
                           "width_pt": 960, "error": str(e) or type(e).__name__, "mtime": 0}
                self.cache[path.name] = new
                out.append(new)
            return out

    def image(self, sha):
        with self.lock:
            return next((d["images"][sha] for d in self.cache.values() if sha in d["images"]), None)

    def slide(self, deck, key):
        with self.lock:
            return next((s for s in self.cache.get(deck, {}).get("slides", []) if s["key"] == key),
                        None)


# ---------------------------------------------------------------------------
# The server
# ---------------------------------------------------------------------------
class Presence:
    """Which tabs are open, and where the user is in the decks.

    A tab counts as open from its first request until it says it is closing. Silence is not closing:
    browsers slow down, freeze and unload background tabs. Idle time is counted in ticks of the
    server's loop, not by the clock, so a sleeping computer adds none."""

    def __init__(self, review, close_after_s):
        self.review, self.close_after = review, close_after_s
        self.lock = threading.Lock()
        self.tabs, self.closed = set(), {}      # closed: {tab: when it said so, by its own clock}
        self.ever = False
        self.idle = self.silent = 0
        self.place = self.saved = review.read().get("place")

    def seen(self, tab, at) -> None:
        with self.lock:
            self.silent = 0
            if tab and at > self.closed.get(tab, 0):    # else sent before the tab closed
                self.tabs.add(tab)
                self.ever, self.idle = True, 0

    def close(self, tab, at) -> None:
        with self.lock:
            self.silent = 0
            self.closed[tab] = at
            self.tabs.discard(tab)

    def move(self, place) -> None:
        if not isinstance(place, dict):
            return
        n = place.get("n")
        with self.lock:
            self.place = {**{k: str(place[k]) for k in ("deck", "key", "shared") if place.get(k)},
                          **({"n": n} if isinstance(n, int) else {})}

    def save(self) -> None:
        with self.lock:
            place = self.place
        if place == self.saved:
            return
        with contextlib.suppress(OSError):              # retried at the next save
            with self.review.edit() as data:
                data["place"] = place
            self.saved = place

    def tick(self) -> str:
        """Call once a second; returns why the viewer should close, or ''."""
        with self.lock:
            self.silent += 1
            self.idle = self.idle + 1 if self.ever and not self.tabs else 0
            if self.idle >= self.close_after:
                return "its browser tab was closed"
            return "no browser tab has used it for hours" if self.silent >= ABANDONED_S else ""


def save_draft(review, decks, body) -> None:
    """Create, update or (when emptied) remove the draft note of one slide, or of a whole deck
    (key None). A slide has at most one draft; sent notes are never edited."""
    deck, key = str(body["deck"]), body.get("key")
    text, action = str(body.get("text") or "").strip(), body.get("action") or None
    if action not in (None, *ACTIONS):
        raise ValueError(f"unknown action {action!r}")
    if text and action is None:
        action = "change"
    slide = decks.slide(deck, key) if key is not None else None
    with review.edit() as data:
        draft = next((n for n in data["notes"] if n["status"] == "draft" and n["deck"] == deck
                      and n["key"] == key), None)
        if not text and (action is None or key is None):    # nothing asked for (any more)
            if draft:
                data["notes"].remove(draft)
            return
        if draft is None:
            draft = {"id": f"n{data['next_id']}", "deck": deck, "key": key, "status": "draft"}
            data["next_id"] += 1
            data["notes"].append(draft)
        draft.update(action=action, text=text, edited=time.strftime("%Y-%m-%d %H:%M:%S"))
        if slide:
            draft.update(slide=slide["n"], sha=slide["sha"], is_figure=slide["is_figure"])


def send_drafts(review) -> int:
    with review.edit() as data:
        drafts = [n for n in data["notes"] if n["status"] == "draft"
                  and (n["text"] or n["action"] != "change")]       # 'change' without words: not yet
        for n in drafts:
            n.update(status="sent", sent=time.strftime("%Y-%m-%d %H:%M:%S"))
        return len(drafts)


def make_handler(review, decks, token, presence):
    class Handler(BaseHTTPRequestHandler):
        protocol_version = "HTTP/1.1"

        def log_message(self, *a):
            pass

        def reply(self, code, body=b"", ctype="application/json", cache="no-store"):
            if not isinstance(body, bytes):
                body = json.dumps(body, ensure_ascii=False).encode("utf-8")
            self.send_response(code)
            self.send_header("Content-Type", ctype)
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", cache)
            self.send_header("X-Content-Type-Options", "nosniff")
            self.send_header("Referrer-Policy", "no-referrer")
            self.end_headers()
            self.wfile.write(body)

        def allowed(self, query) -> bool:
            """Notes become instructions to Claude, so no other web page may read or post them:
            every request needs this run's token, and a loopback Host (DNS rebinding)."""
            host = (self.headers.get("Host") or "").rsplit(":", 1)[0]
            given = self.headers.get("X-Review-Token") or query.get("t", [""])[0]
            return host in ("127.0.0.1", "localhost") and \
                secrets.compare_digest(given.encode("utf-8"), token.encode("utf-8"))

        def do_GET(self):
            url = urlsplit(self.path)
            query = parse_qs(url.query)
            if not self.allowed(query):
                return self.reply(403, b"Open the viewer from the address Claude gave you.",
                                  "text/plain; charset=utf-8")
            if url.path == "/":
                return self.reply(200, (HERE / "viewer.html").read_bytes(),
                                  "text/html; charset=utf-8")
            if url.path.startswith("/img/"):
                found = decks.image(url.path[5:])
                if found is None:
                    return self.reply(404)
                return self.reply(200, found[1], found[0], "private, max-age=86400, immutable")
            if url.path == "/api/state":
                with contextlib.suppress(ValueError):
                    presence.seen(query.get("tab", [""])[0], float(query.get("at", ["0"])[0]))
                state = {"title": review.dir.name, "listening": review.alive("wait"),
                         "decks": [{k: d[k] for k in ("name", "slides", "width_pt", "error", "mtime")}
                                   for d in decks.load()],
                         "notes": review.read()["notes"]}
                rev = hashlib.sha1(json.dumps(state, sort_keys=True).encode("utf-8")).hexdigest()
                same = query.get("rev", [""])[0] == rev
                return self.reply(200, {"same": True} if same else {**state, "rev": rev, "place": presence.place})
            self.reply(404)

        def do_POST(self):
            n = int(self.headers.get("Content-Length") or 0)
            if n > 1_000_000:
                self.close_connection = True
                return self.reply(413)
            raw = self.rfile.read(n)
            url = urlsplit(self.path)
            if not self.allowed(parse_qs(url.query)):
                return self.reply(403)
            try:
                if url.path == "/api/note":
                    save_draft(review, decks, json.loads(raw))
                    return self.reply(200, {"ok": True})
                if url.path == "/api/place":
                    presence.move(json.loads(raw))
                    return self.reply(200, {"ok": True})
                if url.path == "/api/close":
                    body = json.loads(raw)
                    presence.move(body.get("place"))
                    presence.close(str(body["tab"]), float(body["at"]))
                    presence.save()
                    return self.reply(200, {"ok": True})
                if url.path == "/api/send":
                    return self.reply(200, {"sent": send_drafts(review)})
            except (ValueError, KeyError, TypeError) as e:
                return self.reply(400, {"error": str(e)})
            except OSError as e:
                return self.reply(500, {"error": f"could not save the notes: {e}"})
            self.reply(404)

    return Handler


class Server(ThreadingHTTPServer):
    daemon_threads = True
    # On Windows SO_REUSEADDR lets a second server take a port that is already in use
    allow_reuse_address = os.name != "nt"

    def handle_error(self, request, client_address):
        if not isinstance(sys.exc_info()[1], ConnectionError):      # a tab that closed mid-request
            super().handle_error(request, client_address)


def bind(handler, port=None) -> Server:
    """A server on `port`, or on the first free one of PORTS (any free port if all are taken)."""
    for p in ([port] if port is not None else [*PORTS, 0]):
        try:
            return Server(("127.0.0.1", p), handler)
        except OSError as e:
            error = e
    sys.exit(f"port {port} is not available ({error}); leave --port out to use a free one")


def serve(review, driver=None, port=None, browser=True, close_after=CLOSE_AFTER_MIN) -> None:
    address = review.side("url")
    if review.alive("serve") and address.exists():
        url = address.read_text(encoding="utf-8")
        print(f"The viewer is already running: {url}")
        if browser:
            webbrowser.open(url)
        return
    if not review.decks():
        sys.exit(f"no .pptx decks in {review.dir}")
    if driver:
        driver = Path(driver).expanduser().resolve()
        if not driver.is_file():
            sys.exit(f"driver not found: {driver}")
        with review.edit() as data:
            data["driver"] = str(driver)
    token = secrets.token_urlsafe(18)
    decks = Decks(review)
    presence = Presence(review, close_after * 60)
    server = bind(make_handler(review, decks, token, presence), port)
    url = f"http://127.0.0.1:{server.server_address[1]}/?t={token}"
    address.touch(mode=0o600)
    address.write_text(url, encoding="utf-8")
    review.beat("serve")

    def heartbeat():
        ticks = 0
        while True:
            review.beat("serve")
            why = presence.tick()
            if why:
                print(f"The viewer closed itself: {why}. The notes are saved in {review.file}; run "
                      f"serve again to resume.", flush=True)
                server.shutdown()
                return
            ticks += 1
            if ticks % PLACE_EVERY_S == 0:
                presence.save()
            time.sleep(1)

    def stop(*_):
        raise KeyboardInterrupt
    signal.signal(signal.SIGTERM, stop)         # stopped as a background task: clean up as well
    threading.Thread(target=heartbeat, daemon=True).start()
    print(f"Slide viewer: {url}\nNotes file:   {review.file}\nDecks:        "
          + ", ".join(p.name for p in review.decks()), flush=True)
    if browser:
        webbrowser.open(url)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        presence.save()
        for name in ("serve", "url"):
            with contextlib.suppress(OSError):
                review.side(name).unlink()


# ---------------------------------------------------------------------------
# Claude's side
# ---------------------------------------------------------------------------
def figure_files(review) -> dict:
    """{file name: [paths]} of the PNGs in the figure dirs beside the decks."""
    found = {}
    for d in sorted(review.dir.iterdir()):
        if d.is_dir() and "fig" in d.name.lower():
            for p in d.rglob("*.png"):
                found.setdefault(p.name, []).append(p)
    return found


def render(review, data, notes) -> str:
    files = figure_files(review)
    lines = [f"# Slide review: {review.dir}",
             f"Driver: {data.get('driver') or 'not recorded (see the analysis notes file)'}",
             "Slides without a note stay as they are.", ""]
    for deck in dict.fromkeys(n["deck"] for n in notes):
        lines += [f"## {deck}", ""]
        for n in sorted((n for n in notes if n["deck"] == deck),
                        key=lambda n: (n["key"] is not None, n.get("slide") or 0)):
            what = "WHOLE DECK" if n["key"] is None else \
                f"{(n['action'] or 'change').upper()} slide {n.get('slide', '?')}: {n['key']}"
            lines.append(f"### [{n['id']}] {what}")
            if n["key"] is not None and n.get("is_figure"):
                paths = files.get(re.sub(r"#\d+$", "", n["key"]), []) or files.get(n["key"], [])
                lines += [f"file: {p}" for p in paths] or \
                    ["file: not in the figure dirs (the deck may be older than the figures)"]
            if n["text"]:
                lines += ["", *("> " + x for x in n["text"].splitlines())]
            lines.append("")
    return "\n".join(lines)


def pick_up(review, statuses):
    with review.edit() as data:
        notes = [n for n in data["notes"] if n["status"] in statuses]
        for n in notes:
            n["status"] = "working"
    return data, notes


def wait(review) -> int:
    missed = 0
    while True:
        review.beat("wait")
        if any(n["status"] == "sent" for n in review.read()["notes"]):
            with contextlib.suppress(OSError):
                review.side("wait").unlink()
            print(render(review, *pick_up(review, ("sent",))))
            return 0
        # several misses in a row, so waking from sleep doesn't look like a closed viewer
        missed = 0 if review.alive("serve") else missed + 1
        if missed > 15:
            print("The slide viewer is not running (its tab was closed, or it was stopped), so no notes "
                  f"can arrive. Any drafts are saved in {review.file}")
            return 3
        time.sleep(1)


def show(review) -> int:
    if not any(n["status"] in OPEN for n in review.read()["notes"]):
        drafts = sum(n["status"] == "draft" for n in review.read()["notes"])
        print("No open notes." + (f" {drafts} unsent draft(s) in the viewer." if drafts else ""))
        return 0
    print(render(review, *pick_up(review, OPEN)))
    return 0


def answer(review, note_ids, status, text) -> int:
    sent = {n["id"] for n in review.read()["notes"] if n["status"] != "draft"}
    unknown = [i for i in note_ids if i not in sent]
    if unknown:
        print(f"no sent note {', '.join(unknown)} in {review.file}; nothing answered")
        return 1
    with review.edit() as data:
        for note in data["notes"]:
            if note["id"] in note_ids:
                note.update(status=status, reply=text, replied=time.strftime("%Y-%m-%d %H:%M:%S"))
        left = sum(n["status"] in OPEN for n in data["notes"])
    print(f"{', '.join(note_ids)}: {status}. {left} open note(s) left.")
    return 0


def main() -> int:
    for stream in (sys.stdout, sys.stderr):         # Windows consoles default to a legacy code page
        with contextlib.suppress(AttributeError):
            stream.reconfigure(encoding="utf-8")
    ap = argparse.ArgumentParser(description="Review the plugin's decks slide by slide.")
    sub = ap.add_subparsers(dest="cmd", required=True)
    cmds = {c: sub.add_parser(c) for c in ("serve", "wait", "show", "reply")}
    for p in cmds.values():
        p.add_argument("target", help="analysis dir holding the decks, or one .pptx")
    cmds["serve"].add_argument("--driver", help="the plotting driver that builds these decks")
    cmds["serve"].add_argument("--port", type=int, default=None,
                               help=f"default: the first free port of {PORTS[0]}-{PORTS[-1]}")
    cmds["serve"].add_argument("--close-after", type=float, default=CLOSE_AFTER_MIN, metavar="MIN",
                               help="close this long after the last tab is closed (default: %(default)s)")
    cmds["serve"].add_argument("--no-browser", action="store_true")
    cmds["reply"].add_argument("note_ids", nargs="+", metavar="note_id")
    cmds["reply"].add_argument("--status", choices=("done", "question"), required=True)
    cmds["reply"].add_argument("--text", default="")
    a = ap.parse_args()
    review = Review(a.target)
    if a.cmd == "serve":
        try:
            import pptx  # noqa: F401
        except ImportError:
            sys.exit("python-pptx is missing: run this with the env that runs the plotting drivers")
        serve(review, a.driver, a.port, not a.no_browser, a.close_after)
        return 0
    if a.cmd == "wait":
        return wait(review)
    if a.cmd == "show":
        return show(review)
    return answer(review, a.note_ids, a.status, a.text)


if __name__ == "__main__":
    sys.exit(main())
