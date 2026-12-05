/* Accessibility helpers (CODE_REVIEW.md R25.37).
 *
 * - The main content is a landmark that the skip link can reach.
 * - Every plot image gets a text alternative. Shiny's default is "Plot object";
 *   this one names the plot from the nearest heading above it and the tab it
 *   is on, e.g. "Plot: Tumor growth curves (Tumor Growth, Plots)".
 */
$(document).ready(function () {
  // The skip link is the first thing the Tab key reaches.
  $('a.skip-link').prependTo('body');
  var $main = $('.navbar-fixed-top, .navbar').first().nextAll('.container-fluid').first();
  if ($main.length === 0) $main = $('.tab-content').first();
  $main.attr({ id: 'main-content', role: 'main', tabindex: '-1' });
});

(function () {
  function headingFor(el) {
    var node = el;
    for (var depth = 0; node && depth < 8; depth++) {
      var prev = node.previousElementSibling;
      while (prev) {
        var h = $(prev).is('h1,h2,h3,h4,h5,h6,.plot-title,strong') ? $(prev) : $(prev).find('h1,h2,h3,h4,h5,h6,.plot-title').last();
        if (h.length && $.trim(h.text())) return $.trim(h.text());
        prev = prev.previousElementSibling;
      }
      node = node.parentElement;
    }
    return '';
  }
  function tabTrail(el) {
    var names = [];
    $(el).parents('.tab-pane').each(function () {
      var id = this.id;
      if (!id) return;
      var link = $('a[href="#' + id + '"]').first();
      var t = $.trim(link.attr('data-value') || link.text());
      if (t) names.unshift(t);
    });
    return names.join(', ');
  }
  function describe(out) {
    var $out = $(out);
    var label = $out.attr('data-alt') || headingFor(out) || 'Plot';
    var trail = tabTrail(out);
    var text = 'Plot: ' + label + (trail ? ' (' + trail + ')' : '');
    $out.find('img').each(function () {
      if (!this.alt || this.alt === 'Plot object') this.alt = text;
    });
  }
  $(document).on('shiny:value', function (e) {
    var out = document.getElementById(e.name);
    if (!out || !$(out).hasClass('shiny-plot-output')) return;
    setTimeout(function () { describe(out); }, 0);
  });
})();
