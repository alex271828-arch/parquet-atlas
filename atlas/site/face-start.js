// Load the original controller after its filtered index is ready.
(() => {
  const src = document.currentScript.dataset.src;
  FaceFilter.launch(() => {
    const script = document.createElement('script');
    script.src = src;
    script.onerror = () => AtlasUI.announce('Could not load the viewer. Reload the page to try again.');
    document.head.append(script);
  });
})();
