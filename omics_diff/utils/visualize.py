import plotly.express as px
from . import constants

def create_scatter(df, obs_prop="cell_type", title="Dataset", background_image=None, opacity=0.8):
    """
    Create Plotly scatter plot for one dataset with optional background image.
    """
    cmap = get_config_colormap(name="colormap_coloncatlas_98")
    fig = px.scatter(
        df, x="x", y="y", color=obs_prop, title=title,
        custom_data=["cell_id", obs_prop], color_discrete_map=cmap
    )
    fig.update_traces(marker=dict(size=3, opacity=opacity, line=dict(width=0)))
    fig.update_layout(
        height=550,
        width=450,
        margin=dict(l=10,r=10,t=30,b=10),
        xaxis=dict(scaleanchor="y", scaleratio=1),
        yaxis=dict(constrain="domain", autorange="reversed"),  # Added autorange="reversed"
        legend=dict(
            orientation="h",
            yanchor="bottom",
            y=-0.15,
            xanchor="center",
            x=0.48,
            bgcolor="rgba(255,255,255,0.9)",
            bordercolor="lightgray",
            borderwidth=1,
            maxheight=0.1,
            itemsizing="constant",
            font=dict(size=8),
            itemwidth=30,
            tracegroupgap=0,
        )
    )

    if background_image:
        x_min, x_max = df["x"].min(), df["x"].max()
        y_min, y_max = df["y"].min(), df["y"].max()

        fig.add_layout_image(
            dict(
                source=background_image,
                xref="x", yref="y",
                x=x_min,
                y=y_min,  # Changed from y_max to y_min
                sizex=x_max - x_min,
                sizey=y_max - y_min,
                sizing="stretch",
                opacity=0.5,
                layer="below"
            )
        )

    return fig


def get_config_colormap(name="colormap_coloncatlas_98"):
    cmap = None

    if name == "colormap_coloncatlas_98":
        cmap = constants.colormap_coloncatlas_98
    elif name == "colormap_coloncatlas_98_light":
        cmap = constants.colormap_coloncatlas_98_light
    elif name == "colormap_coloncatlas_98_dark":
        cmap = constants.colormap_coloncatlas_98_dark
    elif name == "colormap_crc98_ct_group":
        cmap = constants.colormap_crc98_ct_group
    return cmap