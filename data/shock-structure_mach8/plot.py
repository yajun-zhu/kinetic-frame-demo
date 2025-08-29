import pandas as pd
import matplotlib.pyplot as plt

dsmc = pd.read_csv('dsmc.csv')
shakhov = pd.read_csv('shakhov.csv')
vd = pd.read_csv('present.csv')

plot_styles = {
    'dsmc': {'color': 'red', 'linestyle': 'None', 'marker': 'o', 'label': 'DSMC', 'markerfacecolor': 'none'},
    'shakhov': {'color': 'green', 'linestyle': '--', 'marker': None, 'label': 'Shakhov'},
    'vd': {'color': 'black', 'linestyle': '-', 'marker': None, 'label': 'present'}
}

data = {
    'dsmc': dsmc,
    'shakhov': shakhov,
    'vd': vd
}

variables = {
    'Density': 'shock-density.png',
    'Velocity': 'shock-velocity.png',
    'Temperature': 'shock-temperature.png'
}

for var, filename in variables.items():
    plt.figure(figsize=(8, 6))

    for key in ['dsmc', 'shakhov', 'vd']:
        df = data[key]
        style = plot_styles[key]

        if style['marker'] is not None:
            plt.plot(df['x'], df[var], linestyle=style['linestyle'], marker=style['marker'],
                     color=style['color'], label=style['label'], markerfacecolor=style.get('markerfacecolor', style['color']))
        else:
            plt.plot(df['x'], df[var], linestyle=style['linestyle'], color=style['color'], label=style['label'])

    plt.xlabel('$x/50\lambda$')
    plt.ylabel(var)
#    plt.title(f'{var} Comparison')
    plt.legend()
    plt.grid(True)
    plt.tight_layout()
    plt.savefig(filename, dpi=300)
    plt.close()

print('Plots saved: density.png, velocity.png, temperature.png')
