# src/main.py
import sys
import os
import glob

# Инициализация Orekit
print("Инициализация Orekit...")

# Инициализируем JVM и Orekit с orekit-jpype
import jpype
from jpype import startJVM, getDefaultJVMPath

# Находим JAR файл Orekit
orekit_jars = glob.glob('/usr/local/lib/python3.11/site-packages/orekit/*.jar')
if not orekit_jars:
    # Попробуем найти в других возможных местах
    orekit_jars = glob.glob('/usr/local/lib/python*/site-packages/orekit/*.jar')
if not orekit_jars:
    # Проверим все site-packages
    orekit_jars = glob.glob('/usr/local/lib/python*/site-packages/**/*.jar', recursive=True)
    
if not orekit_jars:
    print("Orekit JAR file not found. Checking installed packages...")
    import subprocess
    result = subprocess.run(['pip', 'show', 'orekit-jpype'], capture_output=True, text=True)
    print(result.stdout)
    raise FileNotFoundError("Orekit JAR file not found")

classpath = ':'.join(orekit_jars)

# Запускаем JVM
if not jpype.isJVMStarted():
    startJVM(getDefaultJVMPath(), f"-Djava.class.path={classpath}")

# Импортируем классы Java ПОСЛЕ запуска JVM
import jpype.imports
from org.orekit.data import DataContext, DirectoryCrawler
from java.io import File

# Указываем путь к данным (берем из переменной окружения или используем по умолчанию)
orekit_data_dir = os.environ.get('OREKIT_DATA', '/app/orekit-data')

# Проверяем существование директории
if not os.path.exists(orekit_data_dir):
    raise FileNotFoundError(f"Orekit data directory not found: {orekit_data_dir}")

# Настраиваем источник данных
data_context = DataContext.getDefault()
data_manager = data_context.getDataProvidersManager()
data_manager.clearProviders()  # Очищаем провайдеры по умолчанию
crawler = DirectoryCrawler(File(orekit_data_dir))
data_manager.addProvider(crawler)

# Импортируем классы Orekit после настройки данных
from org.orekit.data import DataProvidersManager, ZipJarCrawler
from org.orekit.utils import IERSConventions, Constants
from org.orekit.time import TimeScalesFactory, AbsoluteDate, DateComponents, TimeComponents
from org.orekit.frames import FramesFactory
from org.orekit.bodies import CelestialBodyFactory
from org.orekit.orbits import KeplerianOrbit, PositionAngleType
from org.orekit.propagation.analytical import KeplerianPropagator
from java.io import File

print("Orekit успешно инициализирован!")

# Простой пример: создание даты
utc = TimeScalesFactory.getUTC()
date = AbsoluteDate(2024, 6, 15, 12, 0, 0.0, utc)
print(f"Создана дата: {date}")

# Пример создания орбиты
print("\nПример расчета орбиты МКС:")

# Параметры орбиты МКС (примерные)
mu = Constants.EGM96_EARTH_MU
a = 6778000.0  # большая полуось, м
e = 0.0001     # эксцентриситет
i = 51.64      # наклонение, градусы
omega = 0.0    # аргумент перицентра, градусы
raan = 0.0     # долгота восходящего узла, градусы
lM = 0.0       # средняя аномалия, градусы

# Создание орбиты
initialOrbit = KeplerianOrbit(
    a, e, i, omega, raan, lM,
    PositionAngleType.MEAN,
    FramesFactory.getEME2000(),
    date,
    mu
)

print(f"Большая полуось: {initialOrbit.getA():.0f} м")
print(f"Наклонение: {initialOrbit.getI():.2f}°")
print(f"Период обращения: {initialOrbit.getKeplerianPeriod():.0f} сек")

# Простой пропагатор
propagator = KeplerianPropagator(initialOrbit)

# Расчет положения через 1 период
finalDate = date.shiftedBy(initialOrbit.getKeplerianPeriod())
state = propagator.propagate(finalDate)
position = state.getPVCoordinates().getPosition()

print(f"\nПоложение через 1 период:")
print(f"X: {position.getX():.0f} м")
print(f"Y: {position.getY():.0f} м")
print(f"Z: {position.getZ():.0f} м")

print("\nГотово! Orekit работает корректно.")