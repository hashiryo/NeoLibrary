/**
 * 依存関係グラフのページ。
 *
 * ビルド時に buildGraphData (scripts/lib/dependency-graph.ts) が書いた
 * data/graph.json を読み、次の 3 つを描きます。
 *
 *   1. ディレクトリ単位の図 (節をクリックするとそのディレクトリのヘッダの図へ)
 *   2. ヘッダ単位の図 (検索かディレクトリから起点を選び、依存と被依存を広げる)
 *   3. ヘッダごとの一覧 (依存の数、閉包の大きさ、procon-judge の提出数)
 *
 * procon-judge のヘッダごとの要約 (data/headers/index.json) は表示時に読みます。
 * 読めないときは、その列を空けたまま描きます。
 */
(function () {
  'use strict';

  const script = document.currentScript;
  const BASE = (script && script.dataset.base) || '/NeoLibrary';
  const JUDGE =
    (script && script.dataset.judge) || 'https://hashiryo.github.io/procon-judge';

  // neo/base/core などのまとまりごとの色。図の節はディレクトリをこのまとまりで色分けする。
  const GROUP_COLORS = {
    'neo/base/core': '#3b6ea5',
    'neo/base/ds': '#2f8f6b',
    'neo/base/engine': '#7a5ea8',
    'neo/algo/optimize': '#c2650a',
    'neo/algo/count': '#b33a3a',
    'neo/algo/decide': '#8a6d3b',
    'neo/algo/compute': '#4b6b8a',
  };
  const FALLBACK_COLOR = '#6a737d';
  const EDGE_COLORS = {
    normal: '#8a8f98',
    reverse: '#d29922', // 層の下から上への include (core → ds など)
    forbidden: '#f85149', // base → algo の include (ARCHITECTURE.md で禁止)
  };
  // 展開で描く節の上限。全部を広げると 367 本になり読めないので、ここで打ち切る。
  const MAX_NODES = 300;

  const state = {
    paths: [],
    headers: {},
    judge: null,
    dataBytes: 0,
    t0: 0,
    firstDrawMs: 0,
    dirDepth: 3,
    dirHideNormal: false,
    hdrDepth: 1,
    roots: [],
    view: 'dirs',
  };

  const $ = (id) => document.getElementById(id);

  function shortName(p) {
    return p.split('/').pop().replace(/\.hpp$/, '');
  }

  function dirOf(p, depth) {
    const parts = p.split('/');
    parts.pop();
    return parts.slice(0, 1 + depth).join('/');
  }

  function groupOf(p) {
    return p.split('/').slice(0, 3).join('/');
  }

  function colorOf(p) {
    return GROUP_COLORS[groupOf(p)] || FALLBACK_COLOR;
  }

  // 層の順。core が下、engine が上。algo は base の上。
  function layerRank(dir) {
    if (dir === 'neo/base/core' || dir.startsWith('neo/base/core/')) return 0;
    if (dir === 'neo/base/ds' || dir.startsWith('neo/base/ds/')) return 1;
    if (dir === 'neo/base/engine' || dir.startsWith('neo/base/engine/')) return 2;
    return 3;
  }

  function edgeKind(source, target) {
    if (source.startsWith('neo/base/') && target.startsWith('neo/algo/')) {
      return 'forbidden';
    }
    const a = layerRank(source);
    const b = layerRank(target);
    if (a < 3 && b < 3 && a < b) return 'reverse';
    return 'normal';
  }

  function headerPageUrl(p) {
    return BASE + '/' + p.replace(/^neo\//, '').replace(/\.hpp$/, '.html');
  }

  function pageBackground() {
    const c = getComputedStyle(document.body).backgroundColor;
    return c && c !== 'rgba(0, 0, 0, 0)' ? c : '#ffffff';
  }

  // ------------------------------------------------------------
  // スタイル
  // ------------------------------------------------------------

  function graphStyle() {
    const bg = pageBackground();
    return [
      {
        selector: 'node',
        style: {
          'background-color': 'data(color)',
          label: 'data(label)',
          color: '#ffffff',
          'font-size': 11,
          'text-valign': 'center',
          'text-halign': 'center',
          'text-wrap': 'wrap',
          'text-max-width': 'data(w)',
          shape: 'round-rectangle',
          width: 'data(w)',
          height: 28,
          'border-width': 1,
          'border-color': '#00000033',
        },
      },
      {
        selector: 'node:hover',
        style: { 'border-width': 2, 'border-color': '#111111' },
      },
      {
        selector: 'node.root',
        style: { 'border-width': 3, 'border-color': '#e15759' },
      },
      {
        selector: 'edge',
        style: {
          width: 'data(w)',
          opacity: 'data(opacity)',
          'line-color': 'data(color)',
          'target-arrow-color': 'data(color)',
          'target-arrow-shape': 'triangle',
          'curve-style': 'bezier',
          'arrow-scale': 0.9,
        },
      },
      {
        selector: 'edge.labeled',
        style: {
          label: 'data(label)',
          'font-size': 9,
          color: 'data(color)',
          'text-background-color': bg,
          'text-background-opacity': 0.9,
          'text-background-padding': 1,
        },
      },
    ];
  }

  function layoutOptions(rankDir) {
    return {
      name: 'dagre',
      rankDir: rankDir || 'TB',
      nodeSep: 16,
      rankSep: 56,
      edgeSep: 8,
      animate: false,
      fit: true,
      padding: 24,
    };
  }

  // ------------------------------------------------------------
  // ツールチップ
  // ------------------------------------------------------------

  const tip = document.createElement('div');
  tip.className = 'graph-tooltip';
  tip.hidden = true;
  document.body.appendChild(tip);

  function bindTooltip(cy, container) {
    cy.on('mouseover', 'node, edge', (evt) => {
      const d = evt.target.data();
      const text = d.tip || d.label;
      if (!text) return;
      tip.textContent = text;
      tip.hidden = false;
      const pos = evt.target.renderedPosition();
      const rect = container.getBoundingClientRect();
      tip.style.left = Math.round(rect.left + pos.x + 14) + 'px';
      tip.style.top = Math.round(rect.top + pos.y + 14) + 'px';
    });
    cy.on('mouseout', 'node, edge', () => {
      tip.hidden = true;
    });
  }

  // ------------------------------------------------------------
  // タブ
  // ------------------------------------------------------------

  function showView(view) {
    state.view = view;
    for (const panel of document.querySelectorAll('.graph-panel')) {
      panel.hidden = panel.id !== 'panel-' + view;
    }
    for (const btn of document.querySelectorAll('.graph-tab')) {
      const on = btn.dataset.view === view;
      btn.classList.toggle('active', on);
      btn.setAttribute('aria-selected', on ? 'true' : 'false');
    }
    if (view === 'dirs' && dirCy) dirCy.resize();
    if (view === 'headers') {
      if (hdrCy) hdrCy.resize();
      else if (!state.roots.length) {
        $('hdr-status').textContent =
          'ヘッダを検索するか、ディレクトリの図の節をクリックしてください';
      }
    }
  }

  function setupTabs() {
    for (const btn of document.querySelectorAll('.graph-tab')) {
      btn.addEventListener('click', () => {
        if (btn.dataset.view === 'dirs') {
          history.replaceState(null, '', '#dirs');
        } else if (btn.dataset.view === 'table') {
          history.replaceState(null, '', '#table');
        }
        showView(btn.dataset.view);
      });
    }
    $('back-dirs').addEventListener('click', () => {
      history.replaceState(null, '', '#dirs');
      showView('dirs');
    });
  }

  // ------------------------------------------------------------
  // ディレクトリ単位の図
  // ------------------------------------------------------------

  let dirCy = null;

  function setupDirView() {
    const depthSel = $('dir-depth');
    depthSel.value = String(state.dirDepth);
    depthSel.addEventListener('change', () => {
      state.dirDepth = Number(depthSel.value);
      renderDirGraph();
    });
    const hideNormal = $('dir-hide-normal');
    hideNormal.addEventListener('change', () => {
      state.dirHideNormal = hideNormal.checked;
      applyDirEdgeFilter();
    });
    renderDirGraph();
  }

  function dirElements(depth) {
    const counts = new Map(); // dir -> ヘッダ数
    for (const p of state.paths) {
      const d = dirOf(p, depth);
      counts.set(d, (counts.get(d) || 0) + 1);
    }
    const edges = new Map(); // "a\0b" -> { source, target, count, pairs }
    const inCount = new Map();
    const outCount = new Map();
    for (const p of state.paths) {
      const a = dirOf(p, depth);
      for (const t of state.headers[p].deps) {
        const b = dirOf(t, depth);
        if (a === b) continue;
        const key = a + '\u0000' + b;
        let e = edges.get(key);
        if (!e) {
          e = { source: a, target: b, count: 0, pairs: [] };
          edges.set(key, e);
        }
        e.count++;
        if (e.pairs.length < 6) e.pairs.push(p + ' → ' + t);
        outCount.set(a, (outCount.get(a) || 0) + 1);
        inCount.set(b, (inCount.get(b) || 0) + 1);
      }
    }
    return { counts, edges, inCount, outCount };
  }

  function renderDirGraph() {
    if (typeof cytoscape === 'undefined') {
      $('dir-status').textContent = '図の描画の部品を読み込めませんでした。ページを再読み込みしてください';
      return;
    }
    const container = $('cy-dirs');
    const { counts, edges, inCount, outCount } = dirElements(state.dirDepth);
    const elements = [];
    for (const [dir, count] of [...counts.entries()].sort()) {
      // 色で base/ と algo/ は分かるので、名前は 1 段短くする (core/algebra など)。
      const label = dir.replace(/^neo\/(?:base|algo)\//, '') + ' (' + count + ')';
      elements.push({
        data: {
          id: dir,
          label,
          color: colorOf(dir),
          w: Math.max(40, 10 + label.length * 6.5),
          tip:
            dir +
            '\nヘッダ ' + count + ' 本' +
            '\n出す include ' + (outCount.get(dir) || 0) +
            ' / 受ける include ' + (inCount.get(dir) || 0) +
            '\nクリックでこのディレクトリのヘッダの図へ',
        },
        classes: 'dir',
      });
    }
    let anomalyEdges = 0;
    for (const e of edges.values()) {
      const kind = edgeKind(e.source, e.target);
      if (kind !== 'normal') anomalyEdges++;
      elements.push({
        data: {
          id: 'e:' + e.source + '->' + e.target,
          source: e.source,
          target: e.target,
          label: e.count >= 2 ? String(e.count) : '',
          w: Math.min(7, 1 + Math.log2(e.count) * 1.6),
          opacity: kind === 'normal' ? 0.55 : 1,
          color: EDGE_COLORS[kind],
          tip:
            e.source + ' → ' + e.target +
            '\ninclude ' + e.count + ' 本' +
            (kind === 'reverse' ? '\n層の下から上への include' : '') +
            (kind === 'forbidden' ? '\nbase → algo の include (禁止)' : '') +
            (e.pairs.length ? '\n' + e.pairs.join('\n') : ''),
        },
        classes:
          'edge ' + kind + (e.count >= 2 ? ' labeled' : ''),
      });
    }

    if (dirCy) dirCy.destroy();
    dirCy = cytoscape({
      container,
      elements,
      style: graphStyle(),
      // 層を左から右へ並べる。上から下にすると、同じ層に並ぶ節の数で
      // 横に大きく広がり、開いたときの縮小が強すぎて名前が読めない。
      layout: layoutOptions('LR'),
      wheelSensitivity: 0.2,
    });
    bindTooltip(dirCy, container);
    dirCy.on('tap', 'node', (evt) => {
      showHeadersForDir(evt.target.id());
    });

    state.dirEdgeStats = { total: edges.size, anomalies: anomalyEdges };
    applyDirEdgeFilter();
  }

  // 通常の include を隠しても、節の位置は動かさない。並べ直すと縮尺が変わって
  // 異常な辺の場所を見失うので、辺の表示だけを切り替える。
  function applyDirEdgeFilter() {
    if (!dirCy) return;
    if (state.dirHideNormal) {
      dirCy.edges('.normal').style('display', 'none');
    } else {
      dirCy.edges('.normal').style('display', 'element');
    }
    const stats = state.dirEdgeStats || { total: 0, anomalies: 0 };
    $('dir-status').textContent =
      'ディレクトリ ' + dirCy.nodes().length + ' 個 / include の辺 ' +
      (state.dirHideNormal
        ? '異常な ' + stats.anomalies + ' 本だけ（通常の辺は隠しています）'
        : stats.total + ' 本');
  }

  // ------------------------------------------------------------
  // ヘッダ単位の図
  // ------------------------------------------------------------

  let hdrCy = null;

  function setupHeaderView() {
    const input = $('header-search');
    const sugg = $('header-suggest');
    const depthSel = $('hdr-depth');
    depthSel.value = String(state.hdrDepth);
    depthSel.addEventListener('change', () => {
      const v = depthSel.value;
      state.hdrDepth = v === 'all' ? 'all' : Number(v);
      renderHeaderGraph();
    });
    input.addEventListener('input', () => renderSuggestions(input, sugg));
    input.addEventListener('keydown', (evt) => {
      if (evt.key === 'Enter') {
        const first = sugg.querySelector('button');
        if (first) first.click();
        else {
          const q = input.value.trim().toLowerCase();
          const hit = state.paths.find((p) => p.toLowerCase() === q);
          if (hit) setRoots([hit], 'ヘッダ: ' + hit);
        }
      } else if (evt.key === 'Escape') {
        sugg.hidden = true;
      }
    });
    document.addEventListener('click', (evt) => {
      if (evt.target !== input && !sugg.contains(evt.target)) sugg.hidden = true;
    });
  }

  function renderSuggestions(input, sugg) {
    const q = input.value.trim().toLowerCase();
    sugg.textContent = '';
    if (!q) {
      sugg.hidden = true;
      return;
    }
    const matches = [];
    for (const p of state.paths) {
      if (p.toLowerCase().includes(q)) matches.push(p);
    }
    matches.sort((a, b) => {
      const an = shortName(a).toLowerCase();
      const bn = shortName(b).toLowerCase();
      const ap = an.startsWith(q) ? 0 : 1;
      const bp = bn.startsWith(q) ? 0 : 1;
      return ap - bp || a.localeCompare(b);
    });
    const list = document.createElement('div');
    list.className = 'graph-suggest-list';
    for (const p of matches.slice(0, 12)) {
      const item = document.createElement('button');
      item.type = 'button';
      item.className = 'graph-suggest-item';
      const name = document.createElement('span');
      name.className = 's-name';
      name.textContent = shortName(p);
      const path = document.createElement('span');
      path.className = 's-path';
      path.textContent = p;
      item.append(name, path);
      item.addEventListener('click', () => {
        input.value = shortName(p);
        sugg.hidden = true;
        setRoots([p], 'ヘッダ: ' + p);
      });
      list.append(item);
    }
    if (!matches.length) {
      const none = document.createElement('div');
      none.className = 'graph-suggest-none';
      none.textContent = '見つかりませんでした';
      list.append(none);
    }
    sugg.append(list);
    sugg.hidden = false;
  }

  function setRoots(roots, label) {
    state.roots = roots.slice();
    $('hdr-root').textContent = label;
    showView('headers');
    renderHeaderGraph();
  }

  function showHeadersForDir(dir) {
    let roots = state.paths.filter((p) => dirOf(p, state.dirDepth) === dir);
    // 深さを変えたあとに古いリンク (#dir=...) を開いたときのため、前置きでも探す。
    if (!roots.length) roots = state.paths.filter((p) => p.startsWith(dir + '/'));
    if (!roots.length) return;
    setRoots(
      roots,
      'ディレクトリ: ' + dir.replace(/^neo\//, '') + '（' + roots.length + ' 本）',
    );
    history.replaceState(null, '', '#dir=' + encodeURIComponent(dir));
  }

  function expand(roots, depth) {
    const set = new Set(roots);
    let frontier = roots.slice();
    let truncated = false;
    let level = 0;
    while (frontier.length && (depth === 'all' || level < depth)) {
      const next = [];
      for (const p of frontier) {
        const h = state.headers[p];
        for (const q of h.deps.concat(h.reqBy)) {
          if (set.has(q)) continue;
          if (set.size >= MAX_NODES) {
            truncated = true;
            continue;
          }
          set.add(q);
          next.push(q);
        }
      }
      frontier = next;
      level++;
      if (depth === 'all' && level > 60) break;
    }
    return { set, truncated };
  }

  function renderHeaderGraph() {
    if (!state.roots.length) return;
    if (typeof cytoscape === 'undefined') {
      $('hdr-status').textContent = '図の描画の部品を読み込めませんでした。ページを再読み込みしてください';
      return;
    }
    const { set, truncated } = expand(state.roots, state.hdrDepth);
    const roots = new Set(state.roots);
    const elements = [];
    for (const p of set) {
      const label = shortName(p);
      elements.push({
        data: {
          id: p,
          label,
          color: colorOf(p),
          w: Math.max(32, 10 + label.length * 6.5),
          tip: p + '\nクリックでこのヘッダのページを開く',
        },
        classes: 'hdr' + (roots.has(p) ? ' root' : ''),
      });
    }
    let edgeCount = 0;
    for (const p of set) {
      for (const t of state.headers[p].deps) {
        if (!set.has(t)) continue;
        edgeCount++;
        elements.push({
          data: {
            id: 'e:' + p + '->' + t,
            source: p,
            target: t,
            color: EDGE_COLORS.normal,
            w: 1,
            opacity: 0.8,
            tip: p + ' → ' + t,
          },
          classes: 'edge',
        });
      }
    }

    const container = $('cy-headers');
    if (hdrCy) hdrCy.destroy();
    hdrCy = cytoscape({
      container,
      elements,
      style: graphStyle(),
      layout: layoutOptions('LR'),
      wheelSensitivity: 0.2,
    });
    bindTooltip(hdrCy, container);
    hdrCy.on('tap', 'node', (evt) => {
      location.href = headerPageUrl(evt.target.id());
    });

    $('hdr-status').textContent =
      '節 ' + set.size + ' 本 / 辺 ' + edgeCount + ' 本' +
      (truncated ? '（' + MAX_NODES + ' 本で打ち切りました。段数を減らしてください）' : '');
  }

  // ------------------------------------------------------------
  // 一覧の表
  // ------------------------------------------------------------

  const COLUMNS = [
    { key: 'path', label: 'ヘッダ', type: 'text' },
    { key: 'deps', label: '直接依存', type: 'num' },
    { key: 'tdeps', label: '推移依存', type: 'num' },
    { key: 'req', label: '直接被依存', type: 'num' },
    { key: 'treq', label: '推移被依存', type: 'num' },
    { key: 'raw', label: '閉包 (込)', type: 'num' },
    { key: 'stripped', label: '閉包 (抜)', type: 'num' },
    { key: 'subs', label: '提出', type: 'num' },
    { key: 'verified', label: 'verified', type: 'num' },
  ];

  const tableRows = [];
  let sortKey = 'path';
  let sortDir = 1;
  const transDepCache = new Map();
  const transReqCache = new Map();

  function transitive(cache, edgesOf, p) {
    if (cache.has(p)) return cache.get(p);
    const out = new Set();
    cache.set(p, out);
    for (const q of edgesOf(p)) {
      out.add(q);
      for (const r of transitive(cache, edgesOf, q)) out.add(r);
    }
    return out;
  }

  function transitiveDeps(p) {
    return transitive(transDepCache, (q) => state.headers[q].deps, p);
  }

  function transitiveReq(p) {
    return transitive(transReqCache, (q) => state.headers[q].reqBy, p);
  }

  function kb(bytes) {
    return (bytes / 1024).toFixed(1);
  }

  function cell(text, cls) {
    const td = document.createElement('td');
    if (text != null) td.textContent = text;
    if (cls) td.className = cls;
    return td;
  }

  function buildTable() {
    const thead = document.querySelector('#header-table thead tr');
    for (const col of COLUMNS) {
      const th = document.createElement('th');
      th.textContent = col.label;
      th.dataset.key = col.key;
      th.className = 'sortable';
      th.title = columnTitle(col.key);
      th.addEventListener('click', () => {
        if (sortKey === col.key) {
          sortDir = -sortDir;
        } else {
          sortKey = col.key;
          sortDir = col.type === 'text' ? 1 : -1;
        }
        sortTable();
      });
      thead.append(th);
    }

    const tbody = document.querySelector('#header-table tbody');
    const frag = document.createDocumentFragment();
    for (const p of state.paths) {
      const h = state.headers[p];
      const tr = document.createElement('tr');
      tr.dataset.path = p;

      const pathTd = document.createElement('td');
      pathTd.className = 'col-path';
      const a = document.createElement('a');
      a.href = headerPageUrl(p);
      a.textContent = shortName(p);
      a.title = p;
      const pathSpan = document.createElement('span');
      pathSpan.className = 'dep-path';
      pathSpan.textContent = p;
      pathSpan.title = p;
      pathTd.append(a, pathSpan);

      const tdeps = transitiveDeps(p).size;
      const treq = transitiveReq(p).size;

      const rawTd = cell(kb(h.raw), 'num');
      rawTd.title = h.raw + ' bytes (コメント込み)';
      const strippedTd = cell(kb(h.stripped), 'num');
      strippedTd.title = h.stripped + ' bytes (コメント抜き)';

      const subsTd = cell('—', 'num judge-cell');
      subsTd.title = 'procon-judge の記録を読んでいません';
      const verifiedTd = cell('—', 'num judge-cell');
      verifiedTd.title = 'procon-judge の記録を読んでいません';

      tr.append(
        pathTd,
        cell(String(h.deps.length), 'num'),
        cell(String(tdeps), 'num'),
        cell(String(h.reqBy.length), 'num'),
        cell(String(treq), 'num'),
        rawTd,
        strippedTd,
        subsTd,
        verifiedTd,
      );
      frag.append(tr);

      tableRows.push({
        path: p,
        tr,
        deps: h.deps.length,
        tdeps,
        req: h.reqBy.length,
        treq,
        raw: h.raw,
        stripped: h.stripped,
        subs: null,
        verified: null,
        subsTd,
        verifiedTd,
      });
    }
    tbody.append(frag);

    const filter = $('table-filter');
    filter.addEventListener('input', () => applyFilter(filter.value.trim().toLowerCase()));
    applyFilter('');
    sortTable();
  }

  function columnTitle(key) {
    switch (key) {
      case 'path':
        return 'ヘッダのパス';
      case 'deps':
        return '直接 include しているヘッダの数';
      case 'tdeps':
        return '推移的に include しているヘッダの数';
      case 'req':
        return '直接 include している側のヘッダの数';
      case 'treq':
        return '推移的に include している側のヘッダの数。このヘッダを直すと測り直しが広がる';
      case 'raw':
        return 'このヘッダを include した提出に入るライブラリの大きさ（コメント込み、ファイルの合計）';
      case 'stripped':
        return '同じ閉包をコメント抜きで詰めた大きさ。Codeforces の 64 KB と見比べるための概算';
      case 'subs':
        return 'procon-judge でこのヘッダを include している提出の数';
      case 'verified':
        return 'procon-judge の全環境で現行の AC があるか';
      default:
        return '';
    }
  }

  function sortTable() {
    const rows = tableRows.slice().sort((a, b) => {
      const x = a[sortKey];
      const y = b[sortKey];
      if (sortKey === 'path') return sortDir * x.localeCompare(y);
      if (x == null && y == null) return 0;
      if (x == null) return 1;
      if (y == null) return -1;
      return sortDir * (x - y);
    });
    const tbody = document.querySelector('#header-table tbody');
    for (const row of rows) tbody.append(row.tr);
    for (const th of document.querySelectorAll('#header-table th')) {
      th.classList.remove('sorted-asc', 'sorted-desc');
      if (th.dataset.key === sortKey) {
        th.classList.add(sortDir > 0 ? 'sorted-asc' : 'sorted-desc');
      }
    }
  }

  function applyFilter(q) {
    let shown = 0;
    for (const row of tableRows) {
      const on = !q || row.path.toLowerCase().includes(q);
      row.tr.hidden = !on;
      if (on) shown++;
    }
    $('table-count').textContent = shown + ' / ' + tableRows.length + ' 本';
  }

  function applyJudge() {
    const headers = state.judge;
    if (!headers) return;
    for (const row of tableRows) {
      const h = headers[row.path];
      if (!h) {
        row.subs = null;
        row.verified = null;
        row.subsTd.textContent = '—';
        row.subsTd.title = 'このヘッダを使う提出は procon-judge に無い';
        row.verifiedTd.textContent = '—';
        row.verifiedTd.title = 'このヘッダを使う提出は procon-judge に無い';
        continue;
      }
      row.subs = h.submissions;
      row.subsTd.textContent = String(h.submissions);
      row.subsTd.title =
        '提出 ' + h.submissions + ' 本（直接 ' + h.direct + ' 本）' +
        (h.compile_only ? '。コンパイルのみの提出で数えています' : '');
      const envs = h.envs || [];
      const verifiedCount = envs.filter((e) => e.verified).length;
      row.verified = h.verified ? 1 : verifiedCount / Math.max(1, envs.length);
      row.verifiedTd.textContent = h.verified
        ? '✓'
        : verifiedCount + ' / ' + envs.length;
      const lines = [h.verified ? '全環境で現行の AC あり' : '全環境では揃っていない'];
      for (const e of envs) {
        lines.push(
          e.env + ': AC ' + e.ac + ' / 失敗 ' + e.failing +
          ' / 参考 ' + e.stale + ' / 未計測 ' + e.missing,
        );
      }
      row.verifiedTd.title = lines.join('\n');
    }
    sortTable();
  }

  async function fetchJudge() {
    try {
      const res = await fetch(JUDGE + '/data/headers/index.json');
      if (!res.ok) return;
      const data = await res.json();
      if ((data.schema ?? 1) !== 1 || !data.headers) return;
      state.judge = data.headers;
      applyJudge();
    } catch (err) {
      // 表示時に読むデータなので、読めなくてもページは描く。
    }
  }

  // ------------------------------------------------------------
  // 状態の表示と起動
  // ------------------------------------------------------------

  function updateStatus() {
    if (!state.paths.length) return;
    let edges = 0;
    for (const p of state.paths) edges += state.headers[p].deps.length;
    const parts = [
      'ヘッダ ' + state.paths.length + ' 本',
      'include の辺 ' + edges + ' 本',
      'データ ' + kb(state.dataBytes) + ' KB',
    ];
    if (state.firstDrawMs) parts.push('初回描画 ' + Math.round(state.firstDrawMs) + ' ms');
    $('graph-status').textContent = parts.join(' / ');
  }

  function applyHash() {
    const params = new URLSearchParams(location.hash.slice(1));
    if (params.has('header')) {
      const p = params.get('header');
      const depth = params.get('depth');
      if (depth) {
        state.hdrDepth = depth === 'all' ? 'all' : Number(depth);
        $('hdr-depth').value = String(depth);
      }
      if (state.headers[p]) {
        setRoots([p], 'ヘッダ: ' + p);
        return;
      }
    }
    if (params.has('dir')) {
      const dir = params.get('dir');
      if (dir && state.paths.some((p) => p.startsWith(dir + '/'))) {
        showHeadersForDir(dir);
        return;
      }
    }
    if (params.has('table')) {
      showView('table');
      return;
    }
    showView('dirs');
  }

  async function init() {
    state.t0 = performance.now();
    const res = await fetch(BASE + '/data/graph.json');
    if (!res.ok) throw new Error('graph.json を読めませんでした (' + res.status + ')');
    const text = await res.text();
    const data = JSON.parse(text);
    if (data.schema !== 1 || !data.headers) {
      throw new Error('graph.json の形が知らない版です');
    }
    state.headers = data.headers;
    state.paths = Object.keys(data.headers).sort();
    state.dataBytes = new Blob([text]).size;

    setupTabs();
    buildTable();
    setupDirView();
    setupHeaderView();
    applyHash();
    // 開いたときの表示 (図か表) が描き終わるまでを初回描画の時間とする。
    state.firstDrawMs = performance.now() - state.t0;
    updateStatus();
    fetchJudge();
  }

  init().catch((err) => {
    const status = $('graph-status');
    if (status) {
      status.textContent =
        '依存関係のデータを読めませんでした: ' + err.message +
        '。ページを再読み込みしてください。';
    }
  });
})();
