"""Offline Plotly frame export."""
from pathlib import Path
from shutil import which
from subprocess import run
from tempfile import TemporaryDirectory


def write_movie(*, figure, path, fps):
    """Render a Plotly animation in one Chromium session and encode its frames."""
    try:
        from playwright.sync_api import sync_playwright
        from PIL import Image
    except ImportError as error:
        raise ImportError("Install SuPyMode[animation] and run playwright install chromium for movie export.") from error

    video = path.suffix.lower() == ".mp4"
    if video and not which("ffmpeg"):
        raise RuntimeError("Install FFmpeg for MP4 export or choose a GIF.")
    with TemporaryDirectory() as directory:
        root = Path(directory)
        page_file = root / "animation.html"
        figure.write_html(page_file, div_id="movie", auto_play=False, config=dict(displayModeBar=False))
        with sync_playwright() as playwright:
            browser = playwright.chromium.launch(args=["--enable-unsafe-swiftshader"])
            page = browser.new_page(viewport=dict(width=960, height=720))
            page.goto(page_file.as_uri())
            page.add_style_tag(content="body {margin:0; background:#091527}")
            page.evaluate("""async () => {
                const plot = document.getElementById('movie');
                await Plotly.relayout(plot, {width:960, height:720, updatemenus:[], 'margin.b':65});
                if (!plot.querySelector('canvas')) throw Error('WebGL is unavailable');
            }""")
            for number in range(len(figure.frames)):
                page.evaluate("""async name => {
                    await Plotly.animate('movie', [name], {mode:'immediate',
                        frame:{duration:0,redraw:true},transition:{duration:0}});
                }""", str(number))
                page.screenshot(path=root / f"{number:05d}.png")
            browser.close()
        if video:
            run(["ffmpeg", "-v", "error", "-y", "-framerate", str(fps), "-i", str(root / "%05d.png"),
                 "-c:v", "libx264", "-pix_fmt", "yuv420p", "-movflags", "+faststart", str(path.resolve())], check=True)
        else:
            frames = []
            for source in sorted(root.glob("*.png")):
                with Image.open(source) as image:
                    frames.append(image.convert("RGB").quantize(colors=256))
            # GIF timestamps have centisecond precision. Round cumulative time to avoid drift.
            times = [round(index * 100 / fps) * 10 for index in range(len(frames) + 1)]
            frames[0].save(path, save_all=True, append_images=frames[1:], loop=0,
                           duration=[end - start for start, end in zip(times, times[1:])])
