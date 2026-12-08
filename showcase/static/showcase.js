/* Terrain showcase page: parameter panel, world map with window picking, window views (styled / plain / 3-D).
 * API: see server.py. World coordinates: x east, z south; picture row 0 is north (z = frame z0).
 * Language: English or Chinese (button in the header, ?lang=en|zh, remembered in localStorage). */
(function () {
  'use strict';
  const $ = id => document.getElementById(id);

  // ---------------------------------------------------------------- strings
  const T = {
    en: {
      title: 'Terrain showcase',
      intro: 'Terragenesis builds terrain from plate motion, river incision and climate. Generate a world map first, then click a spot on it to compute a window at 960 m.',
      world: 'World', seed: 'Seed', randomSeed: 'Random seed', landLow: 'Land fraction min %', landHigh: 'max %',
      level: 'World map detail', reset: 'Reset parameters', goWorld: 'Generate world map',
      window: 'Window', size: 'Size', goRegion: 'Generate window', recent: 'Recent', cancel: 'Cancel',
      worldMap: 'World map', styled: 'Styled', plain: 'Plain', exag: 'Vertical exaggeration',
      howto3d: 'Drag to rotate, wheel to zoom, right-drag to pan',
      foot: 'Each window is solved on its own, so neighbouring windows do not join seamlessly yet. The world map shows coarse 20 km heights; its rivers are routed on them and smoothed for drawing.',
      levels: {quick: 'Quick: land and sea (50 km cells)', full: 'Full: land, sea and mountains (20 km cells)'},
      levelShort: {quick: 'quick', full: 'full'},
      status: {queued: 'queued', running: 'running', succeeded: 'done', failed: 'failed', cancelled: 'cancelled', interrupted: 'interrupted'},
      groupWorld: 'world', groupRegion: 'window', on: 'on', off: 'off', dblclick: 'Double-click to reset',
      noWorld: 'No world map yet. Set the parameters on the left and click "Generate world map" (full: about 5 minutes; quick: under a minute, but land and sea only).',
      firstWorld: 'Generate a world map first, then click on it to pick the window centre.',
      clickWorld: 'Click on the world map to pick the window centre.',
      plateChanged: 'The "World and plates" parameters changed: a window keeps the plate parameters of its world map. Generate the world map again to use the new ones.',
      pickText: (cx, cz, size, t) => `Window centre (${cx}, ${cz}), ${size} across. Click "Generate window", about ${t}.`,
      jobWorld: lvl => `World map (${lvl})`, jobRegion: km => `Window ${km} km`,
      elapsed: (a, b) => `${a} so far, about ${b} in total`, styling: 'terrain done, drawing the styled picture',
      worldTitle: seed => `World map · seed ${seed}`,
      across: v => `${v} across`, cells: km => `${km} km cells`,
      landShare: (v, lo, hi) => `land ${v} (band ${lo}–${hi})`,
      heights: (p50, mx) => `median land height ${p50}, highest ${mx}`, above2000: v => `${v} of land above 2,000 m`,
      quickOnly: 'quick level shows land and sea only; pick "full" for mountains',
      paramsUsed: 'parameters: ', took: t => `took ${t}`,
      regionTitle: (km, seed) => `Window · ${km} km · seed ${seed}`, cell960: '960 m cells',
      corner: (x, z) => `north-west corner (${x}, ${z})`, land: v => `land ${v}`,
      regionHeights: (p50, p95, mx) => `land height median ${p50}, p95 ${p95}, highest ${mx}`,
      no3d: '3-D view failed: ', noTexture: 'texture not loaded', noHeights: 'heights not loaded',
      none: 'Nothing yet.', histWorld: (seed, lvl) => `World · seed ${seed} · ${lvl}`,
      histRegion: (km, seed) => `Window ${km} km · seed ${seed}`, changedN: n => ` · ${n} parameter${n > 1 ? 's' : ''} changed`,
      approx: t => `about ${t}`, failedOpen: 'Cannot open: ', requestFailed: s => 'request failed ' + s,
      lt1s: 'under 1 s', sec: n => n + ' s', min: n => n + ' min',
    },
    zh: {
      title: '地形展示',
      intro: 'Terragenesis 从板块运动、河流下切和气候出发生成地形。先生成世界地图，再在图上点一下，按 960 m 精度算出一块局部地图。',
      world: '世界', seed: '种子', randomSeed: '随机种子', landLow: '陆地比例下限 %', landHigh: '上限 %',
      level: '世界地图精度', reset: '参数恢复默认', goWorld: '生成世界地图',
      window: '局部地图', size: '边长', goRegion: '生成局部地图', recent: '最近生成', cancel: '取消',
      worldMap: '世界地图', styled: '风格图', plain: '原图', exag: '高度夸张',
      howto3d: '拖动旋转，滚轮缩放，右键拖动平移',
      foot: '每个局部窗口单独求解，相邻窗口目前还拼不严。世界地图是 20 km 的粗高度，图上的大河在这张粗高度上汇流，弯曲是为了画图做的平滑。',
      levels: {quick: '快速：只看海陆（50 km 格）', full: '完整：海陆加山脉（20 km 格）'},
      levelShort: {quick: '快速', full: '完整'},
      status: {queued: '排队中', running: '运行中', succeeded: '已完成', failed: '失败', cancelled: '已取消', interrupted: '已中断'},
      groupWorld: '世界', groupRegion: '局部', on: '开', off: '关', dblclick: '双击恢复默认',
      noWorld: '还没有世界地图。左边设好参数，点"生成世界地图"。完整档约 5 分钟；快速档不到 1 分钟，但只有海陆。',
      firstWorld: '先生成世界地图，再在图上点一下选中心。',
      clickWorld: '在世界地图上点一下，选局部地图的中心。',
      plateChanged: '「世界与板块」的参数改了：局部地图会沿用当前世界地图的板块参数。要用新参数，先重新生成世界地图。',
      pickText: (cx, cz, size, t) => `窗口中心 (${cx}, ${cz})，边长 ${size}。点"生成局部地图"，约 ${t}。`,
      jobWorld: lvl => `世界地图（${lvl}）`, jobRegion: km => `局部地图 ${km} km`,
      elapsed: (a, b) => `已用 ${a}，预计约 ${b}`, styling: '地形已算完，正在风格化出图',
      worldTitle: seed => `世界地图 · 种子 ${seed}`,
      across: v => `${v} 见方`, cells: km => `${km} km 格`,
      landShare: (v, lo, hi) => `陆地 ${v}（区间 ${lo}–${hi}）`,
      heights: (p50, mx) => `陆地高度中位数 ${p50}、最高 ${mx}`, above2000: v => `2,000 m 以上占陆地 ${v}`,
      quickOnly: '快速档只看海陆，要看山脉选「完整」',
      paramsUsed: '参数：', took: t => `用时 ${t}`,
      regionTitle: (km, seed) => `局部地图 · ${km} km · 种子 ${seed}`, cell960: '960 m 格',
      corner: (x, z) => `西北角 (${x}, ${z})`, land: v => `陆地 ${v}`,
      regionHeights: (p50, p95, mx) => `陆地高度中位数 ${p50}、p95 ${p95}、最高 ${mx}`,
      no3d: '3D 打不开：', noTexture: '纹理没取到', noHeights: '高程没取到',
      none: '还没有。', histWorld: (seed, lvl) => `世界 · 种子 ${seed} · ${lvl}`,
      histRegion: (km, seed) => `局部 ${km} km · 种子 ${seed}`, changedN: n => ` · 改了 ${n} 项参数`,
      approx: t => `约 ${t}`, failedOpen: '打不开：', requestFailed: s => '请求失败 ' + s,
      lt1s: '不到 1 秒', sec: n => n + ' 秒', min: n => n + ' 分钟',
    },
  };
  const q0 = new URLSearchParams(location.search);
  let lang = q0.get('lang') || localStorage.getItem('showcase-lang') ||
    ((navigator.language || '').toLowerCase().startsWith('zh') ? 'zh' : 'en');
  if (!T[lang]) lang = 'en';
  const t = () => T[lang];
  const loc = () => (lang === 'zh' ? 'zh-CN' : 'en-US');

  // Parameter texts: English in label/help/note, Chinese in *_zh.
  const pt = (obj, key) => (lang === 'zh' && obj[key + '_zh'] !== undefined) ? obj[key + '_zh'] : obj[key];

  let opts = null, spec = null, values = {}, world = null, region = null, pick = null, current = null, timer = null;
  const views = {world: 'soft', region: 'soft'}, viewers = {}, loaded3d = {};

  const fmtKm = m => Math.round(m / 1000).toLocaleString(loc()) + ' km';
  const fmtM = v => (v === null || v === undefined) ? '—' : Math.round(v).toLocaleString(loc()) + ' m';
  const pct = v => (v === null || v === undefined) ? '—' : (100 * v).toFixed(1) + '%';
  const dur = s => (s === null || s === undefined) ? '—' : s < 1 ? t().lt1s : s < 120 ? t().sec(Math.round(s)) : t().min((s / 60).toFixed(1));

  async function api(path, method = 'GET', body) {
    const r = await fetch('/api' + path, {method, headers: body ? {'Content-Type': 'application/json'} : {}, body: body ? JSON.stringify(body) : undefined});
    const data = await r.json().catch(() => ({}));
    if (!r.ok) {
      let d = data.detail;
      if (Array.isArray(d)) d = d.map(x => (x.msg || '').replace(/^Value error, /, '')).join('; ');
      throw Error(d || t().requestFailed(r.status));
    }
    return data;
  }

  function fmtValue(p, v) {
    if (p.kind === 'bool') return v ? t().on : t().off;
    if (p.kind === 'choice') { const c = p.choices.find(c => c[0] === v) || [v, v, v]; return lang === 'zh' ? c[2] : c[1]; }
    const digits = p.step >= 1 ? 0 : p.step >= 0.1 ? 1 : 2;
    const unit = pt(p, 'unit');
    return Number(v).toFixed(digits) + (unit ? ' ' + unit : '');
  }

  // ---------------------------------------------------------------- static texts
  function applyTexts() {
    document.documentElement.lang = lang === 'zh' ? 'zh-CN' : 'en';
    document.title = t().title + ' · Terragenesis';
    document.querySelectorAll('[data-t]').forEach(el => { const v = t()[el.dataset.t]; if (typeof v === 'string') el.textContent = v; });
    document.querySelectorAll('[data-tt]').forEach(el => { el.title = t()[el.dataset.tt]; });
    $('lang').textContent = lang === 'zh' ? 'English' : '中文';
    if (!opts) return;
    const level = $('level').value || opts.defaults.level;
    $('level').innerHTML = '';
    for (const l of opts.levels) { const o = document.createElement('option'); o.value = l.id; o.textContent = `${t().levels[l.id]}, ${t().approx(dur(l.seconds))}`; $('level').append(o); }
    $('level').value = level;
    controls.length = 0;
    buildParams();
    if (world) showWorld(true); else { $('world-stats').textContent = t().noWorld; $('pick-note').textContent = t().firstWorld; }
    if (region) showRegion(true);
    loadHistory();
  }
  $('lang').onclick = () => { lang = lang === 'zh' ? 'en' : 'zh'; localStorage.setItem('showcase-lang', lang); applyTexts(); };

  // ---------------------------------------------------------------- parameter panel
  function buildParams() {
    const box = $('param-groups');
    box.innerHTML = '';
    for (const g of spec.groups) {
      const panel = document.createElement('section');
      panel.className = 'panel';
      const h = document.createElement('h2'); h.textContent = pt(g, 'label');
      const n = document.createElement('p'); n.className = 'note'; n.textContent = pt(g, 'note');
      panel.append(h, n);
      for (const p of spec.params.filter(x => x.group === g.id)) panel.append(paramControl(p));
      box.append(panel);
    }
  }

  function paramControl(p) {
    const wrap = document.createElement('div');
    wrap.className = 'param' + (p.kind === 'bool' ? ' toggle' : '');
    const head = document.createElement('div');
    head.className = 'param-head';
    const name = document.createElement('b'); name.textContent = pt(p, 'label');
    if (p.applies.length === 1) {
      const tag = document.createElement('span'); tag.className = 'tag'; tag.textContent = p.applies[0] === 'world' ? t().groupWorld : t().groupRegion;
      name.append(tag);
    }
    const val = document.createElement('span'); val.className = 'val';
    head.append(name, val);
    wrap.append(head);
    const refresh = () => {
      val.textContent = fmtValue(p, values[p.id]);
      val.classList.toggle('changed', values[p.id] !== p.default);
      if (p.group === 'world') worldParamsNote();
    };
    if (p.kind === 'bool') {
      const b = document.createElement('input'); b.type = 'checkbox'; b.checked = values[p.id];
      b.onchange = () => { values[p.id] = b.checked; refresh(); };
      head.prepend(b);
      wrap._set = () => { b.checked = values[p.id]; refresh(); };
    } else if (p.kind === 'choice') {
      const row = document.createElement('div'); row.className = 'choices';
      const buttons = p.choices.map(c => {
        const b = document.createElement('button'); b.type = 'button'; b.textContent = lang === 'zh' ? c[2] : c[1];
        b.onclick = () => { values[p.id] = c[0]; sync(); };
        row.append(b); return [c[0], b];
      });
      const sync = () => { buttons.forEach(([id, b]) => b.classList.toggle('active', id === values[p.id])); refresh(); };
      wrap.append(row);
      wrap._set = sync;
    } else {
      const r = document.createElement('input'); r.type = 'range';
      r.min = p.min; r.max = p.max; r.step = p.step; r.value = values[p.id];
      r.oninput = () => { values[p.id] = Number(r.value); refresh(); };
      r.ondblclick = () => { values[p.id] = p.default; r.value = p.default; refresh(); };
      r.title = t().dblclick;
      wrap.append(r);
      wrap._set = () => { r.value = values[p.id]; refresh(); };
    }
    const help = pt(p, 'help');
    if (help) { const h = document.createElement('div'); h.className = 'help'; h.textContent = help; wrap.append(h); }
    wrap._set();
    controls.push(wrap);
    return wrap;
  }
  const controls = [];

  function overrides(kind) {
    const out = {};
    for (const p of spec.params) if (p.applies.includes(kind) && values[p.id] !== p.default) out[p.id] = values[p.id];
    return out;
  }

  function worldParamsNote() {
    if (!world) return;
    const used = world.params.overrides || {};
    const now = overrides('world');
    const same = JSON.stringify(Object.entries(used).sort()) === JSON.stringify(Object.entries(now).sort());
    $('pick-note').textContent = same ? (pick ? pickText() : t().clickWorld) : t().plateChanged;
  }

  // ---------------------------------------------------------------- jobs
  async function submit(path, body) {
    try {
      const job = await api(path, 'POST', body);
      current = job.id; showJob(job); poll();
    } catch (e) { alert(e.message); }
  }

  async function poll() {
    clearTimeout(timer);
    if (!current) return;
    let job;
    try { job = await api('/jobs/' + current); } catch (e) { return; }
    showJob(job);
    if (job.status === 'queued' || job.status === 'running') { timer = setTimeout(poll, 1500); return; }
    current = null;
    $('go-world').disabled = false;
    if (job.status === 'succeeded') await openJob(job);
    loadHistory();
  }

  function showJob(job) {
    const active = job.status === 'queued' || job.status === 'running';
    $('job').hidden = job.status === 'succeeded';
    $('go-world').disabled = active;
    $('go-region').disabled = active || !pick;
    $('cancel').hidden = !active;
    const what = job.kind === 'world' ? t().jobWorld(t().levelShort[job.params.level] || job.params.level) : t().jobRegion(job.params.size_km);
    let line = `${what} · ${t().status[job.status] || job.status}`;
    if (active && job.started) {
      const el = (Date.now() - Date.parse(job.started)) / 1000;
      line += ' · ' + t().elapsed(dur(el), dur(job.estimate_s));
      $('job-bar').style.width = Math.min(96, 100 * el / Math.max(job.estimate_s, 1)) + '%';
    } else $('job-bar').style.width = job.status === 'succeeded' ? '100%' : '0';
    if (job.phase === 'styling') line += ' · ' + t().styling;
    if (job.error) line += ' · ' + job.error;
    $('job-line').textContent = line;
    $('job-log').textContent = (job.log_tail || []).slice(-12).join('\n');
  }

  async function openJob(job) {
    if (job.kind === 'world') {
      world = job; region = null; pick = null;
      $('region-card').hidden = true;
      await showWorld();
    } else {
      region = job;
      const w = await api('/jobs/' + job.params.world_job_id).catch(() => null);
      if (w && w.status === 'succeeded' && (!world || world.id !== w.id)) { world = w; await showWorld(); }
      await showRegion();
    }
  }

  const label = id => pt(spec.params.find(x => x.id === id) || {label: id}, 'label');
  const paramsText = ov => t().paramsUsed + Object.entries(ov).map(([k, v]) => `${label(k)} ${fmtValue(spec.params.find(x => x.id === k), v)}`).join(', ');

  // ---------------------------------------------------------------- world map
  async function showWorld(textOnly) {
    const r = world.result, p = world.params;
    $('world-title').textContent = t().worldTitle(p.seed);
    const parts = [t().across(fmtKm(r.frame_m[2])), t().cells((r.spacing_m / 1000).toFixed(0)), t().landShare(pct(r.land_fraction), pct(p.land_low), pct(p.land_high))];
    if (r.height_p50_m !== undefined) parts.push(t().heights(fmtM(r.height_p50_m), fmtM(r.height_max_m)), t().above2000(pct(r.mountain_fraction_of_land)));
    else parts.push(t().quickOnly);
    const ov = p.overrides || {};
    if (Object.keys(ov).length) parts.push(paramsText(ov));
    parts.push(t().took(dur(world.seconds)));
    $('world-stats').textContent = parts.join(' · ');
    if (textOnly) { worldParamsNote(); return; }
    $('world-window').hidden = true;
    await setView('world', views.world);
    worldParamsNote();
    $('go-region').disabled = !pick;
  }

  function worldGeom() {
    const r = world.result;
    return {x0: r.frame_m[0], z0: r.frame_m[1], side: r.frame_m[2], n: r.shape[0]};
  }

  function pickText() {
    const size = Number($('size').value) * 1000;
    return t().pickText(fmtKm(pick.cx), fmtKm(pick.cz), fmtKm(size), dur(opts.region_seconds[$('size').value]));
  }

  function placeWindow() {
    if (!world || !pick) { $('world-window').hidden = true; return; }
    const g = worldGeom(), size = Number($('size').value) * 1000;
    const img = $('world-img'), w = img.clientWidth, h = img.clientHeight;
    const ox = Math.max(g.x0, Math.min(g.x0 + g.side - size, pick.cx - size / 2));
    const oz = Math.max(g.z0, Math.min(g.z0 + g.side - size, pick.cz - size / 2));
    pick.ox = ox; pick.oz = oz;
    const box = $('world-window');
    box.style.left = ((ox - g.x0) / g.side * w) + 'px';
    box.style.top = ((oz - g.z0) / g.side * h) + 'px';
    box.style.width = box.style.height = (size / g.side * w) + 'px';
    box.hidden = views.world === '3d';
    $('pick-note').textContent = pickText();
  }

  function worldPoint(e) {
    const img = $('world-img'), rect = img.getBoundingClientRect(), g = worldGeom();
    const fx = (e.clientX - rect.left) / rect.width, fz = (e.clientY - rect.top) / rect.height;
    return {cx: g.x0 + fx * g.side, cz: g.z0 + fz * g.side, px: e.clientX - rect.left, py: e.clientY - rect.top};
  }

  $('world-img').addEventListener('click', e => {
    if (!world) return;
    const q = worldPoint(e);
    pick = {cx: q.cx, cz: q.cz};
    placeWindow();
    $('go-region').disabled = !!current;
  });
  $('world-img').addEventListener('mousemove', e => {
    if (!world) return;
    const q = worldPoint(e), hv = $('world-hover');
    hv.hidden = false;
    hv.textContent = `x ${fmtKm(q.cx)}, z ${fmtKm(q.cz)}`;
    hv.style.left = (q.px + 14) + 'px'; hv.style.top = (q.py + 10) + 'px';
  });
  $('world-img').addEventListener('mouseleave', () => { $('world-hover').hidden = true; });
  window.addEventListener('resize', placeWindow);

  // ---------------------------------------------------------------- window
  async function showRegion(textOnly) {
    const p = region.params, r = region.result;
    $('region-card').hidden = false;
    $('region-title').textContent = t().regionTitle(p.size_km, p.seed);
    const ov = p.overrides || {};
    const parts = [t().cell960, t().corner(fmtKm(p.origin_x_m), fmtKm(p.origin_z_m)), t().land(pct(r.land_fraction))];
    if (r.land_elevation_p50_m !== undefined) parts.push(t().regionHeights(fmtM(r.land_elevation_p50_m), fmtM(r.land_elevation_p95_m), fmtM(r.land_elevation_max_m)));
    if (Object.keys(ov).length) parts.push(paramsText(ov));
    parts.push(t().took(dur(region.seconds)));
    $('region-stats').textContent = parts.join(' · ');
    if (textOnly) return;
    await setView('region', views.region);
    $('region-card').scrollIntoView({behavior: 'smooth', block: 'start'});
  }

  // ---------------------------------------------------------------- views (styled / plain / 3-D)
  async function setView(kind, view) {
    views[kind] = view;
    const job = kind === 'world' ? world : region;
    document.querySelectorAll(`#${kind}-tabs button`).forEach(b => b.classList.toggle('active', b.dataset.view === view));
    if (!job) return;
    const img = $(kind + '-img'), canvas = $(kind + '-3d');
    if (kind === 'region') $('exag-row').hidden = view !== '3d';
    if (view === '3d') {
      img.hidden = true; canvas.hidden = false;
      if (kind === 'world') { $('world-window').hidden = true; $('exag-row').hidden = !!region && views.region !== '3d'; }
      try { await load3d(kind, job); } catch (e) { alert(t().no3d + e.message); }
    } else {
      canvas.hidden = true; img.hidden = false;
      img.src = `/api/jobs/${job.id}/image?style=${view}&t=${encodeURIComponent(job.finished || '')}`;
      if (kind === 'world') img.onload = placeWindow;
    }
  }

  async function load3d(kind, job) {
    if (!viewers[kind]) viewers[kind] = new Terrain3D($(kind + '-3d'));
    const v = viewers[kind];
    v.setExaggeration(kind === 'world' ? 12 * Number($('exag').value) / 3 : Number($('exag').value));
    if (loaded3d[kind] === job.id) { v.draw(); return; }
    const [res, image] = await Promise.all([
      fetch(`/api/jobs/${job.id}/heightmap?limit=${kind === 'world' ? 400 : 512}`),
      new Promise((ok, bad) => { const im = new Image(); im.onload = () => ok(im); im.onerror = () => bad(Error(t().noTexture)); im.src = `/api/jobs/${job.id}/texture?t=${encodeURIComponent(job.finished || '')}`; }),
    ]);
    if (!res.ok) throw Error(t().noHeights);
    const buf = await res.arrayBuffer();
    const rows = Number(res.headers.get('X-Rows')), cols = Number(res.headers.get('X-Cols')), spacing = Number(res.headers.get('X-Spacing-M'));
    v.load(new Float32Array(buf), rows, cols, spacing, image);
    loaded3d[kind] = job.id;
  }

  for (const kind of ['world', 'region'])
    document.querySelectorAll(`#${kind}-tabs button`).forEach(b => b.addEventListener('click', () => setView(kind, b.dataset.view)));
  $('exag').addEventListener('input', () => {
    const x = Number($('exag').value);
    $('exag-val').textContent = x + '×';
    if (viewers.region) viewers.region.setExaggeration(x);
    if (viewers.world) viewers.world.setExaggeration(12 * x / 3);
  });

  // ---------------------------------------------------------------- history
  async function loadHistory() {
    const jobs = await api('/jobs').catch(() => []);
    const box = $('history');
    box.innerHTML = '';
    if (!jobs.length) { box.innerHTML = `<span class="muted">${t().none}</span>`; return; }
    for (const j of jobs.slice(0, 30)) {
      const b = document.createElement('button'); b.type = 'button';
      const what = j.kind === 'world' ? t().histWorld(j.params.seed, t().levelShort[j.params.level] || j.params.level) : t().histRegion(j.params.size_km, j.params.seed);
      const n = Object.keys(j.params.overrides || {}).length;
      const left = document.createElement('span'); left.textContent = what + (n ? t().changedN(n) : '');
      const right = document.createElement('span'); right.className = 'st' + (j.status === 'succeeded' ? '' : ' bad');
      right.textContent = `${(j.created || '').slice(5, 16).replace('T', ' ')} ${j.status === 'succeeded' ? '' : t().status[j.status] || j.status}`;
      b.append(left, right);
      b.onclick = async () => {
        if (j.status === 'queued' || j.status === 'running') { current = j.id; poll(); return; }
        if (j.status !== 'succeeded') { const v = await api('/jobs/' + j.id); showJob(v); $('job').hidden = false; return; }
        const full = await api('/jobs/' + j.id);
        await openJob(full);
        if (j.kind === 'world') applyJobParams(full);
      };
      box.append(b);
    }
  }

  function applyJobParams(job) {
    const p = job.params;
    $('seed').value = p.seed; $('land-low').value = Math.round(p.land_low * 100); $('land-high').value = Math.round(p.land_high * 100);
    if (p.level) $('level').value = p.level;
    for (const q of spec.params) if (q.group === 'world') values[q.id] = (p.overrides || {})[q.id] ?? q.default;
    controls.forEach(c => c._set());
  }

  // ---------------------------------------------------------------- buttons
  $('dice').onclick = () => { $('seed').value = Math.floor(Math.random() * 1e9); };
  $('reset').onclick = () => { for (const p of spec.params) values[p.id] = p.default; controls.forEach(c => c._set()); };
  $('size').onchange = placeWindow;
  $('cancel').onclick = () => current && api(`/jobs/${current}/cancel`, 'POST').then(poll);
  $('go-world').onclick = () => {
    const low = Number($('land-low').value) / 100, high = Number($('land-high').value) / 100;
    submit('/world', {seed: Number($('seed').value), level: $('level').value, land_low: low, land_high: high, params: overrides('world')});
  };
  $('go-region').onclick = () => {
    if (!world || !pick) return;
    submit('/region', {world_job_id: world.id, origin_x_m: pick.ox, origin_z_m: pick.oz, size_km: Number($('size').value), params: overrides('region')});
  };

  // ---------------------------------------------------------------- start
  (async function init() {
    applyTexts();
    opts = await api('/options');
    spec = opts.spec;
    for (const p of spec.params) values[p.id] = p.default;
    $('seed').value = opts.defaults.seed;
    $('land-low').value = Math.round(opts.defaults.land_low * 100);
    $('land-high').value = Math.round(opts.defaults.land_high * 100);
    for (const s of opts.region_sizes_km) { const o = document.createElement('option'); o.value = s; o.textContent = `${s} km`; $('size').append(o); }
    $('size').value = '600';
    applyTexts();
    if (!opts.ready) { $('problems').hidden = false; $('problems').textContent = opts.problems.join('; '); }
    const jobs = await api('/jobs').catch(() => []);
    const running = jobs.find(j => j.status === 'queued' || j.status === 'running');
    if (running) { current = running.id; poll(); }
    // ?job=<id>&view=soft|plain|3d opens one picture directly (handy for sharing a link on the LAN)
    const wanted = q0.get('job') && jobs.find(j => j.id === q0.get('job') && j.status === 'succeeded');
    const first = wanted || jobs.find(j => j.kind === 'world' && j.status === 'succeeded');
    if (first) {
      const full = await api('/jobs/' + first.id);
      const view = q0.get('view');
      if (['soft', 'plain', '3d'].includes(view)) views[full.kind] = view;
      await openJob(full);
      if (full.kind === 'world') applyJobParams(full);
    }
  })().catch(e => { $('problems').hidden = false; $('problems').textContent = t().failedOpen + e.message; });
})();
