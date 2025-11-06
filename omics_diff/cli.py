# omics_diff/cli.py
import argparse
import socket
import webbrowser
from .app import create_app
import anndata as ad
from .utils.io import detect_he_image, read_image_file, adata_to_point_df

def find_free_port(start=8050, end=8100):
    for port in range(start, end):
        with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
            try:
                s.bind(("127.0.0.1", port))
                return port
            except OSError:
                continue
    raise RuntimeError("No free port found")

def main():
    parser = argparse.ArgumentParser(prog="omics-diff")
    parser.add_argument("--adata", nargs="*", help="Paths to .h5ad files", default=[])
    parser.add_argument("--port", type=int, default=None)
    parser.add_argument("--open", action="store_true")
    args = parser.parse_args()

    preloaded_adatas=[]
    preloaded_images=[]
    for f in args.adata:
        adata = ad.read_h5ad(f)
        preloaded_adatas.append(adata_to_point_df(adata))
        img_path = detect_he_image(adata)
        preloaded_images.append(read_image_file(img_path) if img_path else None)

    app = create_app(preloaded_adatas, preloaded_images)
    port = args.port or find_free_port()
    url = f"http://127.0.0.1:{port}"
    print(f"Running omics-diff at {url}")
    print("SSH tunnel example if remote: ssh -L {port}:127.0.0.1:{port} user@server")
    if args.open:
        webbrowser.open(url)
    app.run(host="127.0.0.1", port=port, debug=False)