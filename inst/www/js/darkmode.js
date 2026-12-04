/* Dark mode switch: the button around the nav brand's mouse logo
 * (#dark-mode-toggle) toggles body.dark-mode, keeps the choice in
 * localStorage, and says whether it is on (aria-pressed). CODE_REVIEW.md
 * R25.37: it was the image itself, which the keyboard could not reach. */
$(document).ready(function () {
  var DARK_KEY = 'meDashboard_darkMode';

  function show(isDark) {
    $('body').toggleClass('dark-mode', isDark);
    $('#dark-mode-toggle').attr('aria-pressed', isDark ? 'true' : 'false');
  }

  // Restore preference on load
  show(localStorage.getItem(DARK_KEY) === '1');

  $(document).on('click', '#dark-mode-toggle', function () {
    var isDark = !$('body').hasClass('dark-mode');
    show(isDark);
    localStorage.setItem(DARK_KEY, isDark ? '1' : '0');
    if (typeof window.trackEvent === 'function') {
      window.trackEvent('dark_mode_toggled', { enabled: isDark });
    }
  });
});
