/* _motion.js —— 全站滚动显现（IntersectionObserver）
   规矩：
   · 只做"渐入上移"一种原语，样式在 _theme.css 的 .rv/.rv-in；
   · prefers-reduced-motion 或无 IO 时完全不启用（内容照常可见）；
   · 类在 DOMContentLoaded 前挂上（脚本体在 </body> 前同步执行），首帧前完成，不会闪；
   · 已入视口的元素立刻 rv-in；入过场的不再管（unobserve）。
   纪律：改本文件必须全站换一次 ?v= 令牌。 */
(function () {
  'use strict';
  var reduce = false;
  try { reduce = window.matchMedia('(prefers-reduced-motion: reduce)').matches; } catch (e) {}
  if (reduce || !window.IntersectionObserver) return;

  var pending = [];
  var SEL = [
    '.home-hero',
    '.chapter-title',
    // Lesson sections are inside a disclosure. Show their contents immediately.
    // Phase lists stay visible when filtering or jumping to a chapter.
    // Roadmaps live in a disclosure. Display them immediately when opened.
    'section.grid > .card',
    '.plan > div'
  ].join(',');

  function init() {
    var els;
    try { els = document.querySelectorAll(SEL); } catch (e) { return; }
    if (!els || !els.length) return;
    var vh = window.innerHeight || document.documentElement.clientHeight;
    var io = new IntersectionObserver(function (entries) {
      for (var i = 0; i < entries.length; i++) {
        if (entries[i].isIntersecting) {
          entries[i].target.classList.add('rv-in');
          io.unobserve(entries[i].target);
        }
      }
    }, { rootMargin: '0px 0px 12% 0px', threshold: 0.02 });   /* 底部外扩 12%：快滚也赶得上 */
    var batch = 0;
    for (var i = 0; i < els.length; i++) {
      var el = els[i];
      if (el.closest && el.closest('.lab')) continue;      /* 实验面板直接可见，别挡画布 */
      if (el.closest && el.closest('nav')) continue;
      el.classList.add('rv');
      var above = el.getBoundingClientRect().top < vh;      /* 首屏内：同步显现，不参与过渡 */
      if (above) { el.classList.add('rv-in'); continue; }
      el.style.setProperty('--rv-d', (batch % 5) * 40 + 'ms');  /* 每批 5 个的错峰 */
      pending.push(el);
      io.observe(el);
    }
    /* 兜底扫描：IO 被节流/失效的环境里，进入视口的元素 150ms 内强制显现——
       内容永远不被动画扣住。全部显现后自动停表。 */
    if (pending.length) {
      var sweep = setInterval(function () {
        for (var i = pending.length - 1; i >= 0; i--) {
          var el = pending[i];
          var r = el.getBoundingClientRect();
          if (r.top < (window.innerHeight || 900) * 1.12 && r.bottom > 0) {
            el.classList.add('rv-in');
            pending.splice(i, 1);
          }
        }
        if (!pending.length) clearInterval(sweep);
      }, 150);
    }
  }
  /* 窄屏宽表：课文里有些表是裸的 <table>，没包在 .table-wrap 里，而 .lesson 在 ≤900px 是
     overflow:visible ⇒ 表格的最小内容宽度一路漏到文档，390px 视口整页被撑宽（_pagecheck --all 实测：
     AIMD 第 12–17、22、23、25 页与 QM 第 22 页，20–430px）。站内正解本来就是 .table-wrap{overflow-x:auto}，
     这里给"没包的自动补一层"，免得每章课文各自记得、也免得在七份 lesson.css 里各写一条媒体查询。
     只在 main 里做；已经包好的跳过（幂等）；课文是引擎在 DOMContentLoaded 之后注入的，所以配一个去抖观察器。 */
  function wrapBareTables() {
    var scope = document.querySelector('main') || document;
    var ts = scope.querySelectorAll('table');
    for (var i = 0; i < ts.length; i++) {
      var t = ts[i];
      if (t.closest && (t.closest('.table-wrap') || t.closest('.software-matrix-wrap'))) continue;
      if (!t.parentNode) continue;
      var w = document.createElement('div');
      w.className = 'table-wrap';
      w.setAttribute('data-pe-auto-wrap', '1');
      t.parentNode.insertBefore(w, t);
      w.appendChild(t);
    }
  }
  var wrapTimer = 0;
  function scheduleWrap() {
    if (wrapTimer) clearTimeout(wrapTimer);
    wrapTimer = setTimeout(function () { wrapTimer = 0; wrapBareTables(); }, 120);
  }

  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', init);
  else init();
  try {
    wrapBareTables();
    if (window.MutationObserver && document.body) {
      new MutationObserver(scheduleWrap).observe(document.body, { childList: true, subtree: true });
    } else {
      setInterval(wrapBareTables, 800);          /* 没有 MutationObserver 的环境里退化成轮询 */
    }
  } catch (e) { /* 包不上层最多是窄屏要横向拖，不该拖垮动画层 */ }
})();
