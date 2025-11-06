# omics_diff/app.py
import dash
from dash import Dash, dcc, html, Input, Output, State, ALL
import pandas as pd
import traceback
from .utils.io import parse_h5ad_from_contents, adata_to_point_df, detect_he_image
from .utils.visualize import create_scatter

def create_app(preloaded_adatas=None, preloaded_images=None):
    """
    Dash app. Can accept preloaded adatas/images (for CLI startup).
    """
    app = Dash(__name__, suppress_callback_exceptions=True)
    app.title = "omics-diff"

    app.layout = html.Div([
        html.H2("omics-diff — Spatial Omics Visual Comparison"),
        html.P("Upload multiple .h5ad files and optional background images."),
        dcc.Upload(
            id="upload-data",
            children=html.Div(["Drag and drop .h5ad files here or click to select (multiple allowed)"]),
            style={"width": "100%","height": "80px","lineHeight": "80px",
                   "borderWidth": "1px","borderStyle": "dashed","borderRadius": "5px","textAlign": "center"},
            multiple=True
        ),
        html.Div(id="file-list", style={"marginTop": "6px","fontStyle": "italic"}),
        html.Div([
            html.Label("Choose obs property to visualize:"),
            dcc.Dropdown(
                id="obs-prop-dropdown", options=[{"label":"cell_type","value":"cell_type"}],
                value="cell_type", clearable=False
            )
        ], style={"width":"40%","marginTop":"10px"}),
        html.Div([
            html.Label("Point Opacity:"),
            dcc.Slider(
                id="opacity-slider",
                min=0,
                max=1,
                step=0.1,
                value=0.8,
                marks={i/10: str(i/10) for i in range(0, 11, 2)},
                tooltip={"placement": "bottom", "always_visible": True}
            )
        ], style={"width":"40%","marginTop":"10px"}),
        html.Div([
            dcc.Checklist(
                id="show-hover-box",
                options=[{"label": "Show hover tooltips", "value": "show"}],
                value=["show"]  # Default: checked (show tooltips)
            )
        ], style={"width":"40%","marginTop":"10px"}),
        dcc.Store(id="stored-dfs"),
        dcc.Store(id="stored-images"),
        dcc.Store(id="hover-coords"),
        html.Div(id="plots-container", style={"display":"flex","flexWrap":"wrap","gap":"10px","marginTop":"12px"}),
        html.Div(id="hover-info", style={"marginTop":"12px","fontWeight":"bold"})
    ], style={"padding":"12px"})

    # Handle uploads
    @app.callback(
        Output("stored-dfs","data"),
        Output("stored-images","data"),
        Output("file-list","children"),
        Output("obs-prop-dropdown","options"),
        Input("upload-data","contents"),
        State("upload-data","filename"),
        State("stored-dfs","data"),
        State("stored-images","data"),
    )
    def handle_upload(contents_list, filenames, existing_dfs, existing_images):
        dfs = []
        images = []
        all_filenames = []

        if existing_dfs:
            dfs = [pd.read_json(s, orient="records") for s in existing_dfs]
        if existing_images:
            images = list(existing_images)

        obs_candidates = set()

        for df in dfs:
            obs_candidates.update([c for c in df.columns if c not in ("x","y","cell_id")])

        if contents_list:
            all_filenames.extend(filenames)
            for contents, fname in zip(contents_list, filenames):
                try:
                    adata = parse_h5ad_from_contents(contents, fname)
                    df = adata_to_point_df(adata, obs_prop="cell_type")
                    dfs.append(df)
                    obs_candidates.update([c for c in df.columns if c not in ("x","y","cell_id")])
                    img = detect_he_image(adata, version="hires")
                    images.append(img if img is not None else None)
                except Exception as e:
                    tb = traceback.format_exc()
                    print(f"Error processing {fname}:\n{tb}")
                    return dash.no_update, dash.no_update, f"Failed: {e}", dash.no_update

            file_list_display = html.Ul([html.Li(f"Dataset {i+1}") for i in range(len(dfs))])
        else:
            file_list_display = html.Ul([html.Li(f"Dataset {i+1}") for i in range(len(dfs))])

        obs_options = [{"label":str(o),"value":str(o)} for o in sorted(obs_candidates)]
        if not obs_options:
            obs_options=[{"label":"cell_type", "value":"cell_type"}]

        dfs_serial = [d.to_json(orient="records") for d in dfs]
        return dfs_serial, images, file_list_display, obs_options

    # Update hover coordinates store - change to click
    @app.callback(
        Output("hover-coords","data"),
        Input({"type":"compare-graph","index":ALL},"clickData"),  # Changed from hoverData
    )
    def update_hover_coords(all_click_data):
        for cd in all_click_data:
            if cd and cd.get("points"):
                point = cd["points"][0]
                return {"x": point.get("x"), "y": point.get("y")}
        return None

    # render plots with crosshairs
    @app.callback(
        Output("plots-container","children"),
        Input("stored-dfs","data"),
        Input("stored-images","data"),
        Input("obs-prop-dropdown","value"),
        Input("opacity-slider","value"),
        Input("hover-coords","data"),
        Input("show-hover-box","value")  # Add checkbox input
    )
    def render_plots(dfs_serial, images, obs_prop, opacity, hover_coords, show_hover_box):
        if not dfs_serial:
            return "No data"
        dfs = [pd.read_json(s, orient="records") for s in dfs_serial]

        plots = []
        for i, df in enumerate(dfs):
            fig = create_scatter(
                df, obs_prop=obs_prop, title=f"Dataset {i+1}",
                background_image=images[i], opacity=opacity
            )

            # Control hover mode based on checkbox
            if show_hover_box and "show" in show_hover_box:
                fig.update_layout(hovermode='closest')
            else:
                fig.update_layout(hovermode=False)  # Disable hover tooltips

            # Add crosshair lines if hover coordinates exist
            if hover_coords and hover_coords.get("x") is not None and hover_coords.get("y") is not None:
                hover_x = hover_coords["x"]
                hover_y = hover_coords["y"]

                fig.add_shape(
                    type="line",
                    x0=hover_x, x1=hover_x,
                    y0=df["y"].min(), y1=df["y"].max(),
                    line=dict(color="black", width=2, dash="dash"),
                    layer="above"
                )

                fig.add_shape(
                    type="line",
                    x0=df["x"].min(), x1=df["x"].max(),
                    y0=hover_y, y1=hover_y,
                    line=dict(color="black", width=2, dash="dash"),
                    layer="above"
                )

            plots.append(html.Div(dcc.Graph(
                id={"type":"compare-graph","index":i},
                figure=fig,
                style={"flex":"0 0 420px"}
            )))
        return plots

    # hover info - change to click and persist
    @app.callback(
        Output("hover-info","children"),
        Input({"type":"compare-graph","index":ALL},"clickData"),
        State("stored-dfs","data"),
        State("obs-prop-dropdown","value"),
        State("hover-info","children")  # Add current state to preserve it
    )
    def show_hover(all_click_data, dfs_serial, obs_prop, current_info):
        if not dfs_serial:
            return "Upload data to begin."
        dfs = [pd.read_json(s, orient="records") for s in dfs_serial]

        clicked_idx, clicked_point = None, None
        for idx, cd in enumerate(all_click_data):
            if cd and cd.get("points"):
                clicked_idx, clicked_point = idx, cd["points"][0]
                break

        if clicked_point is None:
            # Return the current info instead of default message to preserve it
            return current_info if current_info else "Click on a point in any panel to compare across datasets."

        click_x = clicked_point.get("x")
        click_y = clicked_point.get("y")

        if click_x is None or click_y is None:
            return current_info if current_info else "Click on a point in any panel to compare across datasets."

        tolerance = 10
        rows = []
        rows.append(html.Div(
            f"Position: ({click_x:.1f}, {click_y:.1f})",
            style={"fontWeight":"bold", "marginBottom":"8px"})
        )

        for i, df in enumerate(dfs):
            nearby = df[
                ((df["x"] - click_x).abs() < tolerance) &
                ((df["y"] - click_y).abs() < tolerance)
            ].copy()

            if len(nearby) > 0:
                nearby["distance"] = ((nearby["x"] - click_x)**2 + (nearby["y"] - click_y)**2)**0.5
                closest = nearby.loc[nearby["distance"].idxmin()]
                val = closest.get(obs_prop, "<missing>")
                cell_id_nearby = closest.get("cell_id", "unknown")
                dist = closest["distance"]
                rows.append(html.Div(
                    f"Dataset {i+1}: {val} (cell: {cell_id_nearby}, dist: {dist:.1f})",
                    style={"backgroundColor": "lightblue" if i == clicked_idx else "white",
                           "padding": "4px", "marginBottom": "2px"}
                ))
            else:
                rows.append(html.Div(
                    f"Dataset {i+1}: No cell nearby",
                    style={"backgroundColor": "lightblue" if i == clicked_idx else "white",
                           "padding": "4px", "marginBottom": "2px", "fontStyle": "italic"}
                ))

        return html.Div(rows)

    return app