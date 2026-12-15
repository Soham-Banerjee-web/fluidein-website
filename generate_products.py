from pathlib import Path
from html import escape

products = [
    {
        "slug": "fluidmec",
        "name": "Fluidmec",
        "title": "FLUIDMEC.",
        "category": "Scientific computing",
        "number": "01",
        "accent": "#4235ff",
        "video": "fluidmec.mp4",
        "tagline": "From physics to computation.",
        "description": (
            "An open-source scientific Python library "
            "connecting fluid mechanics, mathematical "
            "modelling and computational engineering."
        ),
        "heading": "Engineering, expressed in code.",
        "intro": (
            "Fluidmec transforms governing equations "
            "into reusable computational tools. "
            "Built for students, engineers and researchers, "
            "it brings analytical methods, numerical models "
            "and scientific visualisation into one ecosystem."
        ),
        "features": [
            ("Fluid mechanics",
             "Fundamental engineering relationships, "
             "fluid properties and dimensionless numbers."),
            ("Wave mechanics",
             "Linear wave theory, dispersion, "
             "wave kinematics and energy transport."),
            ("Hydrodynamics",
             "Wave and current loading, Morison's equation "
             "and offshore structural calculations."),
            ("Sediment transport",
             "Particle dynamics, settling, bedload "
             "and suspended sediment modelling."),
            ("Buoyancy-driven flows",
             "Stratification, internal waves, gravity "
             "currents, turbulent jets and plumes."),
            ("Scientific visualisation",
             "Engineering plots, numerical verification "
             "and animated scientific results."),
        ],
        "metrics": [
            ("510", "Public APIs in v0.5.0"),
            ("7,755", "Passing regression tests"),
            ("99.10%", "Statement coverage"),
        ],
        "final_title": "Start computing.",
        "final_text": (
            "Explore the complete API reference, "
            "installation guide, mathematical assumptions "
            "and worked engineering examples."
        ),
        "url": "https://fluidmec.fluidein.com/",
        "button": "Explore documentation",
        "secondary": (
            "https://github.com/Soham-Banerjee-web/fluidmec",
            "View source code"
        ),
    },
    {
        "slug": "academy",
        "name": "EFM Academy",
        "title": "EFM ACADEMY.",
        "category": "Engineering education",
        "number": "02",
        "accent": "#087eaa",
        "video": "academy.mp4",
        "tagline": "Understand the science behind the flow.",
        "description": (
            "An independent educational platform "
            "connecting mathematics, physics and "
            "engineering fluid mechanics."
        ),
        "heading": "Knowledge without boundaries.",
        "intro": (
            "EFM Academy provides structured learning "
            "resources that connect mathematical foundations "
            "with practical engineering concepts."
        ),
        "features": [
            ("Mathematics",
             "Calculus, differential equations, vectors "
             "and mathematical foundations."),
            ("Fluid fundamentals",
             "Conservation laws, fluid properties "
             "and governing equations."),
            ("Computational fluid dynamics",
             "Numerical discretisation, turbulence "
             "and simulation fundamentals."),
            ("Wave mechanics",
             "Wave propagation, dispersion "
             "and water-wave theory."),
            ("Hydrodynamic loading",
             "Engineering forces on coastal "
             "and offshore structures."),
            ("Environmental flows",
             "Buoyancy-driven flows, sediment transport "
             "and environmental fluid mechanics."),
        ],
        "metrics": [
            ("08", "Learning subject areas"),
            ("STEM", "Engineering focused"),
            ("Open", "Educational access"),
        ],
        "final_title": "Keep learning.",
        "final_text": (
            "Explore structured lessons, mathematical "
            "explanations and engineering revision resources."
        ),
        "url": "https://academy.fluidein.com/",
        "button": "Enter the academy",
        "secondary": None,
    },
    {
        "slug": "flunav",
        "name": "Flunav",
        "title": "FLUNAV.",
        "category": "Marine intelligence",
        "number": "03",
        "accent": "#304aff",
        "video": "flunav.mp4",
        "tagline": "Intelligence beneath the surface.",
        "description": (
            "A research initiative exploring "
            "physics-informed intelligence for "
            "autonomous marine navigation."
        ),
        "heading": "A new direction for marine autonomy.",
        "intro": (
            "Flunav explores the integration of physical "
            "knowledge, scientific computing and machine "
            "learning for civilian marine exploration "
            "and environmental observation."
        ),
        "features": [
            ("Physics-informed intelligence",
             "Research into models informed by "
             "physical relationships and constraints."),
            ("Marine navigation",
             "Research into environmental awareness "
             "and autonomous navigation."),
            ("Mission planning",
             "Exploring intelligent planning for "
             "scientific survey missions."),
            ("Environmental modelling",
             "Representing currents, waves "
             "and marine environmental conditions."),
            ("Scientific integration",
             "Connecting research with the "
             "Fluidmec computational ecosystem."),
            ("Simulation and verification",
             "Evaluating research concepts "
             "in controlled simulation environments."),
        ],
        "metrics": [
            ("AI", "Research direction"),
            ("Physics", "Informed modelling"),
            ("R&D", "Current project status"),
        ],
        "final_title": "Explore what comes next.",
        "final_text": (
            "Flunav is currently in research and development. "
            "Public documentation will become available "
            "when the initial research release is ready."
        ),
        "url": None,
        "button": "Documentation forthcoming",
        "secondary": None,
    },
    {
        "slug": "flusim",
        "name": "Flusim",
        "title": "FLUSIM.",
        "category": "Marine simulation",
        "number": "04",
        "accent": "#008f9d",
        "video": "flusim.mp4",
        "tagline": "Simulate before you navigate.",
        "description": (
            "A proposed modular simulation platform "
            "for surface and underwater marine vehicles."
        ),
        "heading": "A virtual ocean for engineering.",
        "intro": (
            "Flusim aims to provide a flexible simulation "
            "environment for marine vehicle dynamics, "
            "environmental interaction and engineering research."
        ),
        "features": [
            ("Marine vehicle dynamics",
             "Planned support for surface and "
             "underwater vehicle models."),
            ("Ocean environments",
             "Representation of waves, currents "
             "and environmental conditions."),
            ("Modular architecture",
             "A proposed plug-and-play approach "
             "to vehicle and environment integration."),
            ("Scientific visualisation",
             "Visual exploration of simulated "
             "marine engineering scenarios."),
            ("Software integration",
             "Planned interfaces with scientific "
             "computing and research tools."),
            ("Verification environments",
             "Controlled numerical experiments "
             "for evaluating marine vehicle models."),
        ],
        "metrics": [
            ("3D", "Planned environment"),
            ("Modular", "Design architecture"),
            ("R&D", "Current project status"),
        ],
        "final_title": "The next simulation frontier.",
        "final_text": (
            "Flusim is currently in development. "
            "Technical documentation and integration guides "
            "will follow the initial software release."
        ),
        "url": None,
        "button": "Documentation forthcoming",
        "secondary": None,
    },
]

navigation = "\n".join(
    f'<a href="../{p["slug"]}/">{p["name"]}</a>'
    for p in products
)

for p in products:
    features = "\n".join(
        f"""
        <article class="feature reveal">
            <span class="feature-number">{i:02d}</span>
            <h3>{escape(name)}</h3>
            <p>{escape(description)}</p>
        </article>
        """
        for i, (name, description)
        in enumerate(p["features"], 1)
    )

    metrics = "\n".join(
        f"""
        <div class="metric reveal">
            <strong>{escape(value)}</strong>
            <span>{escape(label)}</span>
        </div>
        """
        for value, label in p["metrics"]
    )

    if p["url"]:
        action = (
            f'<a class="cta primary" href="{p["url"]}">'
            f'{p["button"]} <span>↗</span></a>'
        )
    else:
        action = (
            '<p class="eyebrow" role="status">'
            'Documentation forthcoming</p>'
            '<a class="cta" href="../">'
            'Return to Fluidein <span>↗</span></a>'
        )

    if p["secondary"]:
        url, label = p["secondary"]
        action += (
            f'<a class="cta" href="{url}">'
            f'{label} <span>↗</span></a>'
        )

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
    <meta charset="UTF-8">
    <meta name="viewport"
          content="width=device-width, initial-scale=1.0">
    <meta name="description"
          content="{escape(p['description'], quote=True)}">
    <meta name="theme-color" content="#09090d">

    <title>{p['name']} | Fluidein</title>

    <link rel="canonical"
          href="https://fluidein.com/{p['slug']}/">

    <link rel="stylesheet" href="../shared/product.css">

    <style>
        :root {{ --accent: {p['accent']}; }}
    </style>
</head>

<body>
<div class="video-stage" aria-hidden="true">
                <video
                    class="product-video"
                    muted
                    loop
                    playsinline
                    preload="metadata"
                    src="../assets/{p['video']}">
                </video>
            </div>


    <header class="navbar">
        <a class="brand" href="../">FLUIDEIN.</a>

        <nav class="nav-links" aria-label="Main navigation">
            <a href="../">Home</a>

            <details class="product-menu">
                <summary>Products ▾</summary>
                <div class="dropdown">
                    {navigation}
                </div>
            </details>

            <a href="#about">About</a>
        </nav>

        <span class="nav-index">
            {p['number']} / 04
        </span>
    </header>

    <main>
        <section class="hero">

            

            <div class="hero-content">
                <p class="eyebrow">
                    {p['number']} / {p['category']}
                </p>

                <div class="title-wrap">
                    <h1>{p['title']}</h1>
                </div>

                <p class="hero-tagline">
                    {p['tagline']}
                </p>

                <p class="hero-description">
                    {p['description']}
                </p>

                <a class="cta" href="#about">
                    Discover technology <span>↓</span>
                </a>
            </div>

            <div class="hero-footer">
                <div class="scene-number">
                    {p['number']} <span>/ 04</span>
                </div>

                <span class="scroll-label">
                    SCROLL TO EXPLORE
                </span>

                <button class="motion-toggle"
                        type="button"
                        aria-label="Toggle background video">
                    PLAY VIDEO
                </button>
            </div>

        </section>

        <section class="section" id="about">

            <div class="section-label reveal">
                01 — Introduction
            </div>

            <h2 class="reveal">{p['heading']}</h2>

            <p class="intro-copy reveal">
                {p['intro']}
            </p>

        </section>

        <section class="metrics"
                 aria-label="Product information">
            {metrics}
        </section>

        <section class="section" id="capabilities">

            <div class="section-label reveal">
                02 — Technology
            </div>

            <h2 class="reveal">Built to explore.</h2>

            <div class="feature-grid">
                {features}
            </div>

        </section>

        <section class="section destination"
                 id="documentation">

            <div class="section-label reveal">
                03 — Discover more
            </div>

            <h2 class="reveal">{p['final_title']}</h2>

            <p class="reveal">{p['final_text']}</p>

            <div class="action-group reveal">
                {action}
            </div>

        </section>
    </main>

    <footer>
        <span>FLUIDEIN — Science. Computation. Exploration.</span>
        <a href="../">Return to ecosystem ↗</a>
    </footer>

    <script src="../shared/product.js" defer></script>
</body>
</html>
"""

    path = Path(p["slug"]) / "index.html"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(html, encoding="utf-8")

    print("CREATED:", path)

print("PASS: All four product pages generated.")
