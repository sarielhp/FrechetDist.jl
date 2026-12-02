// The morphing player of the examples gallery (examples/webpage/generate_examples.jl
// copies it to the top of the gallery). It replaces the movies of the old web page:
// each animation is a small data file that calls FDPlayer.create with the two curves
// and the morphing, and the player draws it on a canvas, with play/pause and a slider.
// FDPlayer.slides steps through a list of images (the refinement frames).
//
// The data (a data file stores it in FD_DATA[name] and then calls FDPlayer.create):
// coordinates are integers (the curves scaled into [0, 10000]), flat arrays
// [x1, y1, x2, y2, ...]:
//   P, Q     the two curves;
//   p, q     the morphing: p[i] on P is matched to q[i] on Q, and between consecutive
//            entries both points move along straight segments;
//   mode     "leash": the curves, and the leash between the two moving points, each
//            step taking time in proportion to how far the two points move;
//            "morph": the curve that morphs P into Q (the point (1 - t) p + t q of
//            every pair), over P and Q in gray;
//   vertices draw the vertices of the curves;
//   seconds  the duration of one pass.
"use strict";

// The data of the animations of a page, by name, so that an animation can reuse the
// data of another one in another mode.
const FD_DATA = {};

const FDPlayer = (() => {
  const GREEN = "#00cc00";
  const BLUE = "#0000cc";
  const RED = "#ff0000";
  const GRAY = "#4d4d4d";
  const MAX_WIDTH = 800;

  const pairs = (a) => {
    const out = [];
    for (let i = 0; i + 1 < a.length; i += 2) out.push([a[i], a[i + 1]]);
    return out;
  };

  // The extent of the curves: [xmax, ymax] (the minimum is 0).
  const extent = (curves) => {
    let xm = 1;
    let ym = 1;
    for (const c of curves) {
      for (const [x, y] of c) {
        xm = Math.max(xm, x);
        ym = Math.max(ym, y);
      }
    }
    return [xm, ym];
  };

  // The start time of every step of the morphing, in [0, 1]: the steps take time in
  // proportion to the distance both points travel.
  const stepTimes = (p, q) => {
    const t = [0];
    for (let i = 1; i < p.length; i++) {
      const dp = Math.hypot(p[i][0] - p[i - 1][0], p[i][1] - p[i - 1][1]);
      const dq = Math.hypot(q[i][0] - q[i - 1][0], q[i][1] - q[i - 1][1]);
      t.push(t[i - 1] + dp + dq);
    }
    const total = t[t.length - 1] || 1;
    return t.map((x) => x / total);
  };

  const lerp = (a, b, s) => [a[0] + (b[0] - a[0]) * s, a[1] + (b[1] - a[1]) * s];

  // The two matched points at time u in [0, 1] (binary search over the step times).
  const leashAt = (anim, u) => {
    const { p, q, times } = anim;
    if (p.length === 1) return [p[0], q[0]];
    let lo = 0;
    let hi = times.length - 1;
    while (hi - lo > 1) {
      const mid = (lo + hi) >> 1;
      if (times[mid] <= u) lo = mid;
      else hi = mid;
    }
    const span = times[hi] - times[lo];
    const s = span > 0 ? Math.min(1, Math.max(0, (u - times[lo]) / span)) : 1;
    return [lerp(p[lo], p[hi], s), lerp(q[lo], q[hi], s)];
  };

  const strokePath = (ctx, pts, color, width) => {
    if (pts.length === 0) return;
    ctx.strokeStyle = color;
    ctx.lineWidth = width;
    ctx.lineJoin = "round";
    ctx.lineCap = "round";
    ctx.beginPath();
    ctx.moveTo(pts[0][0], pts[0][1]);
    for (let i = 1; i < pts.length; i++) ctx.lineTo(pts[i][0], pts[i][1]);
    ctx.stroke();
  };

  const dots = (ctx, pts, color, r) => {
    ctx.fillStyle = color;
    for (const [x, y] of pts) {
      ctx.beginPath();
      ctx.arc(x, y, r, 0, 2 * Math.PI);
      ctx.fill();
    }
  };

  // Draws the frame at time u in [0, 1].
  const draw = (anim, u) => {
    const { ctx, canvas, scale, pad, P, Q } = anim;
    const dpr = window.devicePixelRatio || 1;
    ctx.setTransform(1, 0, 0, 1, 0, 0);
    ctx.fillStyle = "#ffffff";
    ctx.fillRect(0, 0, canvas.width, canvas.height);
    ctx.setTransform(dpr * scale, 0, 0, dpr * scale, dpr * pad, dpr * pad);
    const px = 1 / scale; // one CSS pixel in data units
    if (anim.mode === "morph") {
      strokePath(ctx, P, GRAY, px);
      strokePath(ctx, Q, GRAY, px);
      const R = anim.p.map((a, i) => lerp(a, anim.q[i], u));
      strokePath(ctx, R, GREEN, 3 * px);
      if (anim.vertices) dots(ctx, R, GREEN, 3 * px);
      return;
    }
    strokePath(ctx, P, GREEN, 2.5 * px);
    strokePath(ctx, Q, BLUE, 2.5 * px);
    if (anim.vertices) {
      dots(ctx, P, GREEN, 3 * px);
      dots(ctx, Q, BLUE, 3 * px);
    }
    const [a, b] = leashAt(anim, u);
    strokePath(ctx, [a, b], RED, 4 * px);
  };

  const button = (label) => {
    const b = document.createElement("button");
    b.type = "button";
    b.textContent = label;
    b.style.minWidth = "5em";
    return b;
  };

  const controls = (box) => {
    const bar = document.createElement("div");
    bar.style.cssText = "display:flex;gap:8px;align-items:center;max-width:" + MAX_WIDTH + "px";
    box.appendChild(bar);
    return bar;
  };

  // Sets up the canvas, the controls and the animation loop for the element with this id.
  const create = (id, data) => {
    const box = document.getElementById(id);
    if (!box) return;
    const P = pairs(data.P);
    const Q = pairs(data.Q);
    const p = pairs(data.p);
    const q = pairs(data.q);
    const [xm, ym] = extent([P, Q, p, q]);
    const pad = 8;
    const width = Math.min(MAX_WIDTH, (box.parentElement || document.body).clientWidth || MAX_WIDTH);
    const scale = Math.min((width - 2 * pad) / xm, (2 * width - 2 * pad) / ym);
    const canvas = document.createElement("canvas");
    const cssW = Math.ceil(xm * scale + 2 * pad);
    const cssH = Math.ceil(ym * scale + 2 * pad);
    const dpr = window.devicePixelRatio || 1;
    canvas.width = Math.round(cssW * dpr);
    canvas.height = Math.round(cssH * dpr);
    canvas.style.cssText = "width:" + cssW + "px;height:" + cssH + "px;border:1px solid #999;max-width:100%";
    box.appendChild(canvas);

    const anim = {
      ctx: canvas.getContext("2d"), canvas, scale, pad, P, Q, p, q,
      mode: data.mode || "leash", vertices: !!data.vertices,
      times: stepTimes(p, q),
    };
    const seconds = data.seconds || 20;

    const bar = controls(box);
    const play = button("Pause");
    const slider = document.createElement("input");
    slider.type = "range";
    slider.min = "0";
    slider.max = "1000";
    slider.value = "0";
    slider.style.flex = "1";
    bar.append(play, slider);

    let u = 0;
    let running = true;
    let last = null;
    const show = () => {
      draw(anim, u);
      slider.value = String(Math.round(u * 1000));
    };
    const tick = (now) => {
      if (!running) return;
      if (last !== null) {
        u += (now - last) / 1000 / seconds;
        if (u > 1) u = 0;
      }
      last = now;
      show();
      requestAnimationFrame(tick);
    };
    const setRunning = (on) => {
      running = on;
      play.textContent = on ? "Pause" : "Play";
      last = null;
      if (on) requestAnimationFrame(tick);
    };
    play.addEventListener("click", () => setRunning(!running));
    slider.addEventListener("input", () => {
      setRunning(false);
      u = Number(slider.value) / 1000;
      show();
    });
    show();
    // Animate only while visible, so a page of many players stays light.
    if ("IntersectionObserver" in window) {
      running = false;
      play.textContent = "Play";
      new IntersectionObserver((entries) => {
        for (const e of entries) {
          if (e.isIntersecting && !running && play.dataset.user !== "paused") setRunning(true);
          if (!e.isIntersecting && running) setRunning(false);
        }
      }).observe(canvas);
      play.addEventListener("click", () => {
        play.dataset.user = running ? "" : "paused";
      });
    } else {
      setRunning(true);
    }
  };

  // Steps through images (with captions) in the element with this id.
  const slides = (id, urls, seconds) => {
    const box = document.getElementById(id);
    if (!box || urls.length === 0) return;
    const img = document.createElement("img");
    img.style.maxWidth = "100%";
    const label = document.createElement("span");
    const prev = button("Previous");
    const next = button("Next");
    const play = button("Play");
    box.appendChild(img);
    controls(box).append(prev, play, next, label);
    let k = 0;
    let timer = null;
    const show = () => {
      img.src = urls[k];
      label.textContent = (k + 1) + " / " + urls.length;
    };
    const stop = () => {
      clearInterval(timer);
      timer = null;
      play.textContent = "Play";
    };
    prev.addEventListener("click", () => { stop(); k = (k + urls.length - 1) % urls.length; show(); });
    next.addEventListener("click", () => { stop(); k = (k + 1) % urls.length; show(); });
    play.addEventListener("click", () => {
      if (timer) return stop();
      play.textContent = "Pause";
      timer = setInterval(() => { k = (k + 1) % urls.length; show(); }, 1000 * (seconds || 1));
    });
    show();
  };

  return { create, slides };
})();
