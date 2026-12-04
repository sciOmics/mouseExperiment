// Navbar layout and tab management helpers
// Extracted from inline JS in app.R (issue 3.3)

$(document).ready(function() {
  // Move Log, Help and About to a right-aligned nav list
  var $mainNav = $('.navbar-nav:first');
  var logLi      = $mainNav.find('a[data-value="Log"]').closest('li').detach();
  var helpLi     = $mainNav.find('a[data-value="Help"]').closest('li').detach();
  var citationLi = $mainNav.find('a[data-value="About"]').closest('li').detach();
  var $rightNav  = $('<ul class="nav navbar-nav navbar-right" id="nav-right"></ul>');
  $rightNav.append(logLi).append(helpLi).append(citationLi);
  // Bootstrap 5: no .navbar-collapse wrapper — append directly to .container-fluid
  var $container = $mainNav.closest('.container-fluid, .navbar-collapse');
  if ($container.length === 0) $container = $mainNav.parent();
  $container.append($rightNav);


  // Mark main nav for centering via CSS
  $mainNav.addClass('navbar-center');

  // Cross-nav active-state sync:
  // Bootstrap only clears 'active' within the same <ul>. Because Help/Citation
  // live in #nav-right (a separate <ul>), clicking a main-nav tab leaves them
  // visually active, causing a double-click requirement.
  // Solution: clear active from the *other* nav whenever a tab is clicked.
  $(document).on('click', '#nav-right a[data-value]', function() {
    $mainNav.find('li.active').removeClass('active');
  });
  $(document).on('click', '.navbar-center a[data-value]', function() {
    $('#nav-right li.active').removeClass('active');
  });
});

// Disabled tabs (CODE_REVIEW.md R25.37): they stay in the Tab order, say why
// they are disabled (title, aria-disabled), and do not open. The click is
// stopped in the capture phase, before Bootstrap's tab handler; a mouse click
// and Enter on the focused link both arrive as a click.
document.addEventListener('click', function (e) {
  var a = e.target && e.target.closest ? e.target.closest('.nav-tab-disabled > a, .nav-tab-disabled > .nav-link') : null;
  if (a) { e.preventDefault(); e.stopImmediatePropagation(); }
}, true);

function navTabLinks(val) {
  return $('.navbar-nav li a[data-value="' + val + '"], #nav-right li a[data-value="' + val + '"]');
}
function disableNavTab(val, why) {
  var $a = navTabLinks(val);
  $a.closest('li').addClass('nav-tab-disabled');
  $a.attr({ 'aria-disabled': 'true', 'title': why || 'Load data on the Data tab first.' });
}
function enableNavTab(val) {
  var $a = navTabLinks(val);
  $a.closest('li').removeClass('nav-tab-disabled');
  $a.removeAttr('aria-disabled').removeAttr('title');
}
window.disableNavTab = disableNavTab;
window.enableNavTab  = enableNavTab;
