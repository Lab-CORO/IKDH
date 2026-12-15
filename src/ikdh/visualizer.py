import asyncio
import json
import os
import threading
import time
import webbrowser


class Visualizer:
    """Live 3D visualizer: streams robot state to the IKDH web interface via WebSocket.

    Usage::

        import ikdh
        robot = ikdh.load_robot("fanuc_crx_10ia.yaml")
        vis = ikdh.Visualizer().open()   # starts server, opens browser tab

        q = [0, 0, 0, 0, 90, 0]
        vis.show(robot, q)               # update 3D view

        path = robot.moveJ(q, [10, -20, 30, 0, 60, 0], n_points=60)
        vis.animate(robot, path)         # play motion
    """

    def __init__(self, port: int = 8765):
        self._port = port
        self._clients: set = set()
        self._loop = asyncio.new_event_loop()
        self._ready = threading.Event()
        t = threading.Thread(target=self._run, daemon=True, name="ikdh-visualizer")
        t.start()
        self._ready.wait(timeout=3.0)

    # ------------------------------------------------------------------
    # Internal server

    def _run(self):
        asyncio.set_event_loop(self._loop)
        self._loop.run_until_complete(self._serve())

    async def _serve(self):
        try:
            import websockets
        except ImportError:
            raise ImportError(
                "websockets is required for the Visualizer — install it with:\n"
                "    pip install websockets"
            )

        async def handler(ws):
            self._clients.add(ws)
            try:
                await ws.wait_closed()
            finally:
                self._clients.discard(ws)

        async with websockets.serve(handler, "localhost", self._port):
            self._ready.set()
            await asyncio.Future()  # run until the thread is killed

    def _broadcast(self, msg: dict):
        data = json.dumps(msg)

        async def _send():
            dead = set()
            for ws in list(self._clients):
                try:
                    await ws.send(data)
                except Exception:
                    dead.add(ws)
            self._clients -= dead

        asyncio.run_coroutine_threadsafe(_send(), self._loop)

    # ------------------------------------------------------------------
    # Public API

    def open(self, url: str | None = None) -> "Visualizer":
        """Open the IKDH web interface in the default browser, pre-connected to this server.

        Pass a custom *url* (e.g. ``http://localhost:8787/ikdh.html``) if you are
        serving the page with a local HTTP server; otherwise the bundled file is
        opened directly via ``file://``.
        """
        if url is None:
            web = os.path.realpath(
                os.path.join(os.path.dirname(__file__), "..", "..", "web", "ikdh.html")
            )
            url = f"file://{web}"
        full = f"{url}?ws=localhost:{self._port}"
        webbrowser.open(full)
        return self

    def show(self, robot, q) -> "Visualizer":
        """Load *robot* into the 3D view and set joint angles *q* (degrees, length-6)."""
        self._broadcast(_dh_msg(robot))
        self._broadcast({"type": "q", "q": [float(v) for v in q]})
        return self

    def animate(self, robot, path, fps: float = 30) -> "Visualizer":
        """Play a motion *path* (list of length-6 joint configs, degrees) at *fps*."""
        self._broadcast(_dh_msg(robot))
        self._broadcast({
            "type": "animate",
            "qs":  [[float(v) for v in q] for q in path],
            "fps": float(fps),
        })
        return self


def _dh_msg(robot) -> dict:
    dh, lim = robot.dh, robot.limits
    return {
        "type":  "dh",
        "name":  robot.name,
        "a":     [float(v) for v in dh.a],
        "d":     [float(v) for v in dh.d],
        "alpha": [float(v) for v in dh.alpha],
        "theta": [float(v) for v in dh.theta],
        "lo":    [float(v) for v in lim.lo],
        "hi":    [float(v) for v in lim.hi],
    }
