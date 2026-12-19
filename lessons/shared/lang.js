// Chosen before the page is drawn, so that only one language ever shows: ?lang=fr|en in the
// address, else the lang cookie (the one slashbin.net sets), else the browser's language.
// Classic script, loaded right after <body>; shared/lesson.mjs takes over from there.
(function () {
  var q = new URLSearchParams(location.search).get('lang');
  var c = document.cookie.match(/(?:^|;\s*)lang=(fr|en)/);
  var lang = q === 'fr' || q === 'en' ? q : c ? c[1] : /^fr\b/i.test(navigator.language || '') ? 'fr' : 'en';
  if (q === lang) document.cookie = 'lang=' + lang + '; path=/; max-age=2592000; SameSite=Lax';
  document.documentElement.lang = lang;
  document.body.dataset.lang = lang;
})();
